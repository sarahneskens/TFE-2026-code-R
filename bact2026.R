library(dada2)
library(ShortRead)
library(dplyr)
library(stringr)
library(biomformat)
library(tidyr)
library(phyloseq)
library(ggplot2)
library(vegan)
library(ggVennDiagram)

# ------------------------------
# PATHS
# ------------------------------
path_raw <- "/home/pmmf/Bureau/new16S"
path <- file.path(path_raw, "16S_pipeline")
dir.create(path, showWarnings = FALSE)

fnFs <- sort(list.files(path_raw, pattern="_R1_001.fastq.gz", full.names=TRUE))
fnRs <- sort(list.files(path_raw, pattern="_R2_001.fastq.gz", full.names=TRUE))

# ------------------------------
# CUTADAPT
# ------------------------------
cutadapt <- "/usr/bin/cutadapt"

FWD <- "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGCCTACGGGNGGCWGCAG"
REV <- "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGGACTACHVGGGTATCTAATCC"

path.cut <- file.path(path, "cutadapt")
dir.create(path.cut, showWarnings=FALSE)

fnFs.cut <- file.path(path.cut, basename(fnFs))
fnRs.cut <- file.path(path.cut, basename(fnRs))

FWD.RC <- dada2:::rc(FWD)
REV.RC <- dada2:::rc(REV)

for(i in seq_along(fnFs)){
  system2(cutadapt,
          args=c(
            "-g", FWD,
            "-a", REV.RC,
            "-G", REV,
            "-A", FWD.RC,
            "-n", "2",
            "--minimum-length", "50",
            "-o", fnFs.cut[i],
            "-p", fnRs.cut[i],
            fnFs[i], fnRs[i]
          ))
}

# ------------------------------
# Filtrage
# ------------------------------
filt_path <- file.path(path, "filtered")
dir.create(filt_path, showWarnings = FALSE)
filtFs <- file.path(filt_path, basename(fnFs.cut))
filtRs <- file.path(filt_path, basename(fnRs.cut))

filterAndTrim(fnFs.cut, filtFs, fnRs.cut, filtRs,
              maxN=0, truncQ=2, minLen=50, rm.phix=TRUE,
              compress=TRUE, multithread=TRUE)

# ------------------------------
# Apprentissage des erreurs
# ------------------------------
set.seed(100)
subsetFs <- filtFs[1:min(3,length(filtFs))]
subsetRs <- filtRs[1:min(3,length(filtRs))]

errF <- learnErrors(subsetFs, nbases=1e7, multithread=TRUE)
errR <- learnErrors(subsetRs, nbases=1e7, multithread=TRUE)

plotErrors(errF, nominalQ=TRUE)
plotErrors(errR, nominalQ=TRUE)
dev.off()

# ------------------------------
# Dereplication
# ------------------------------
derepFs <- derepFastq(filtFs, verbose=TRUE)
derepRs <- derepFastq(filtRs, verbose=TRUE)
names(derepFs) <- sapply(strsplit(basename(filtFs), "_"), `[`, 1)
names(derepRs) <- sapply(strsplit(basename(filtRs), "_"), `[`, 1)

# ------------------------------
# DADA (inférence ASV)
# ------------------------------
dadaFs <- dada(derepFs, err=errF, multithread=TRUE)
dadaRs <- dada(derepRs, err=errR, multithread=TRUE)

# ------------------------------
# Merge pairs
# ------------------------------
mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose=TRUE)

# ------------------------------
# Table de séquences
# ------------------------------
seqtab <- makeSequenceTable(mergers)
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE)


# ------------------------------
# Assignation taxonomique SILVA
# ------------------------------
silva_train <- "/home/pmmf/silva_nr99_v138.2_toSpecies_trainset.fa.gz"
silva_species <- "/home/pmmf/silva_v138.2_assignSpecies.fa.gz"

taxa <- assignTaxonomy(seqtab.nochim, silva_train, multithread = TRUE, tryRC = TRUE)
taxa <- addSpecies(taxa, silva_species)

# ------------------------------
# Export FASTA des ASVs
# ------------------------------
asv_seqs <- colnames(seqtab.nochim)
asv_headers <- paste0(">ASV", seq_along(asv_seqs))
asv_fasta <- c(rbind(asv_headers, asv_seqs))
writeLines(asv_fasta, file.path(path, "ASVs_denoised_dada.fasta"))

# ------------------------------
# BLAST
# ------------------------------
blastn <- "/usr/bin/blastn"
blast_db <- "/home/pmmf/blast/16S_ribosomal_RNA/16S_ribosomal_RNA"

system2(blastn, args = c(
  "-query", file.path(path, "ASVs_denoised_dada.fasta"),
  "-db", blast_db,
  "-outfmt", shQuote("6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore"),
  "-num_threads", "20",
  "-max_target_seqs", "5",
  "-out", file.path(path, "ASV_blast_results.txt")
))

# Sauvegarde
saveRDS(seqtab.nochim, file.path(path, "seqtab_final.rds"))
write.table(taxa, file.path(path, "taxa_silva.tsv"), sep="\t", quote=FALSE)

# ------------------------------
# NORMALISATION
# ------------------------------
seqtab_final <- seqtab.nochim
taxa_final <- taxa

# retirer échantillons vides
seqtab_final <- seqtab_final[, colSums(seqtab_final) > 0]

# retirer ASVs vides
seqtab_final <- seqtab_final[rowSums(seqtab_final) > 0, ]

# sécurité
if(nrow(seqtab_final) == 0 | ncol(seqtab_final) == 0){
  stop("Table ASV vide après filtrage")
}

# ------------------------------
# ALIGNEMENT
# ------------------------------
taxa_final <- taxa_final[colnames(seqtab_final), , drop = FALSE]

# sécurité alignement
if(any(is.na(rownames(taxa_final)))){
  stop("Taxonomie non alignée avec seqtab")
}

# ------------------------------
# phyloseq
# ------------------------------
ps <- phyloseq(
  otu_table(seqtab_final, taxa_are_rows = FALSE),
  tax_table(as.matrix(taxa_final))
)

# ------------------------------
# PICRUST2
# ------------------------------
con <- file(file.path(path, "asv_picrust2.fasta"), "w")

for(i in seq_along(asv_seqs)) {
  writeLines(c(paste0(">ASV", i), asv_seqs[i]), con)
}

close(con)
{
  cat("seqtab:", paste(dim(seqtab), collapse="x"), "-", sum(seqtab), "reads\n")
  
  seqtab_picrust <- t(seqtab)
  # CORRECTION : noms basés sur les NOUVELLES dimensions
  rownames(seqtab_picrust) <- paste0("ASV", seq_len(nrow(seqtab_picrust)))
  
  biom_obj <- make_biom(as.matrix(seqtab_picrust))
  write_biom(biom_obj, file.path(path, "table_picrust2.biom"))


seqtab_t <- t(seqtab)
asv_seqs <- getSequences(colnames(seqtab))
sink(file.path(path, "asv_picrust2.fasta"))
for(i in 1:length(asv_seqs)) {
  cat(paste0(">ASV", i), "\n", asv_seqs[i], "\n", sep="")
}
sink()

cat("picrust2_pipeline.py -s table_picrust2.biom -i asv_picrust2.fasta -o picrust2_out --stratified\n")




# Récupérer séquences depuis DADA2
asv_seqs <- names(unlist(dadaRs)) 
sink(file.path(path, "asv_picrust2.fasta"))
for(i in seq_along(asv_seqs)) {
  cat(paste0(">ASV", i), "\n", asv_seqs[i], "\n", sep="")
}
sink()


########

# 1. Tables prêtes
otu_df <- as.data.frame(t(seqtab_final))
otu_df$ASV <- rownames(otu_df)

taxa_df <- as.data.frame(taxa_final)
taxa_df$ASV <- rownames(taxa_df)
taxa_df <- taxa_df[!is.na(taxa_df$ASV) & taxa_df$ASV != "", ]

# 2. Format long
otu_long <- otu_df %>%
  pivot_longer(-ASV, names_to = "SampleID", values_to = "Reads") %>%
  filter(Reads > 0)

# 3. Fusion + nettoyage
merged_clean <- otu_long %>%
  left_join(taxa_df[, c("ASV", "Genus")], by = "ASV") %>%
  filter(!is.na(Genus)) %>%
  filter(!Genus %in% c("No_Hit", "Unclassified", "")) %>%
  filter(!str_detect(Genus, "^(Bin|clade|group|possible|uncultured)$")) %>%
  mutate(Genus = str_replace_all(Genus, "\\$|\\$", ""),
         Genus = str_trim(str_to_title(Genus)))

# 4. Table finale des genres
genre_sample <- merged_clean %>%
  group_by(Genus, SampleID) %>%
  summarise(Reads = sum(Reads), .groups = "drop") %>%
  pivot_wider(names_from = SampleID, values_from = Reads, values_fill = 0) %>%
  arrange(desc(rowSums(select(., -Genus))))

# garder l'ordre des échantillons
sample_order <- colnames(genre_sample)[colnames(genre_sample) != "Genus"]

#genre_long
genre_sample_long <- genre_sample %>%
  pivot_longer(
    cols = all_of(sample_order),
    names_to = "SampleID",
    values_to = "Reads"
  ) %>%
  mutate(
    SampleID = factor(SampleID, levels = sample_order)
  ) %>%
  arrange(SampleID, Genus)
write.csv(genre_sample_long, "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/16S/16S_pipeline/graph/genre_long.csv")

#------------
# suite
#------------

library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(ggplot2)
library(tibble)
library(openxlsx)
library(readr)
library(ggVennDiagram)


# Fichiers

genre_long <- read_csv("C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/bact/table2/genre_long.csv")
write.xlsx(genre_long, "C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/bact/table2/genre_long.xlsx")

variete_file <- "C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/variété.xlsx"
variete <- read_excel(variete_file)
# Nettoyage variété
variete <- variete %>%
  mutate(
    Sample = as.character(Sample),
    Traet = ifelse(Traet == "Monoculture", "Aloga", Traet)
  )


genre_long <- genre_long %>%
  rename(Sample = SampleID) %>%
  mutate(
    Sample = str_trim(as.character(Sample)),
    Sample = str_remove(Sample, "-.*")
  )
genre_long <- genre_long %>% 
  select(-1)

bact_var <- genre_long %>%
  left_join(variete, by = "Sample")

top10 <- bact_var %>%
  group_by(Sample) %>%
  arrange(desc(Reads), .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  ungroup()


write.xlsx(top10,"C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/bact/table2/top10_complet.xlsx")

bact_prop <- top10 %>%
  group_by(Sample) %>%
  mutate(
    prop = Reads / sum(Reads) * 100
  ) %>%
  ungroup()

ggplot(bact_prop, aes(x = Sample, y = prop, fill = Genus)) +
  geom_bar(stat = "identity") +
  facet_wrap(~ Site, scales = "free_x") +
  labs(
    title = "Top 10 genres les plus abondants par échantillon (en %)",
    x = "Échantillon",
    y = "Proportion (%)",
    fill = "Genre"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

#diagramme de venn genre par site
genres_site <- bact_var %>%
  group_by(Site) %>%
  summarise(Genus = list(unique(Genus)))

venn_list <- genres_site$Genus
names(venn_list) <- genres_site$Site

ggVennDiagram(venn_list) +
  scale_fill_gradient(low = "white", high = "#009E73") +
  labs(title = "Diagramme de Venn des genres bactériens par site")

#diagramme de venn des genres par treat 
bact_treat <- bact_var %>%
  filter(Traet %in% c("Aloga", "Sotoumon", "Mixte"))

genres_treat <- bact_treat %>%
  group_by(Traet) %>%
  summarise(Genus = list(unique(Genus)))

venn_list <- genres_treat$Genus
names(venn_list) <- genres_treat$Traet

ggVennDiagram(venn_list) +
  scale_fill_gradient(low = "white", high = "#009E73") +
  labs(title = "Diagramme de Venn des genres bactériens selon le traitement")

#diagramme de venn des genres par culture
bact_culture <- bact_var %>% 
  filter(!is.na(Culture))

genres_culture <- bact_culture %>%
  group_by(Culture) %>%
  summarise(Genus = list(unique(Genus)))

venn_list <- genres_culture$Genus
names(venn_list) <- genres_culture$Culture

ggVennDiagram(venn_list) +
  scale_fill_gradient(low = "white", high = "#009E73") +
  labs(title = "Diagramme de Venn des genres bactériens selon la culture")

#heatmap

AO <- top10 %>% filter(Site == "AO")
GP <- top10 %>% filter(Site == "GP")

AO_abondance <- AO %>%
  group_by(Traet, Genus) %>%
  summarise(total_reads = sum(Reads), .groups = "drop")

AO_rel <- AO_abondance %>%
  group_by(Traet) %>%
  mutate(pourcentage = total_reads / sum(total_reads) * 100) %>%
  ungroup()

AO_wide <- AO_rel %>%
  select(Genus, Traet, pourcentage) %>%
  pivot_wider(
    names_from = Traet,
    values_from = pourcentage,
    values_fill = 0
  )

AO_diff <- AO_wide %>%
  mutate(
    Aloga_diff = Aloga - Temoin,
    Gingembre_diff = Gingembre - Temoin,
    Taro_diff = Taro - Temoin
  )

AO_heatmap <- AO_diff %>%
  select(Genus, Aloga_diff, Gingembre_diff, Taro_diff) %>%
  pivot_longer(
    cols = -Genus,
    names_to = "Traitement",
    values_to = "Difference"
  )
ggplot(AO_heatmap,
       aes(x = Traitement, y = Genus, fill = Difference)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(Difference, 1)), size = 3) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  labs(title = "Variation des genres bactériens (AO) vs témoin") +
  theme_minimal()

GP_abondance <- GP %>%
  group_by(Traet, Genus) %>%
  summarise(total_reads = sum(Reads), .groups = "drop")

GP_rel <- GP_abondance %>%
  group_by(Traet) %>%
  mutate(pourcentage = total_reads / sum(total_reads) * 100) %>%
  ungroup()

GP_wide <- GP_rel %>%
  select(Genus, Traet, pourcentage) %>%
  pivot_wider(
    names_from = Traet,
    values_from = pourcentage,
    values_fill = 0
  )

GP_diff <- GP_wide %>%
  mutate(
    Aloga_diff = Aloga - Temoin,
    Mixte_diff = Mixte - Temoin,
    Niebe_diff = Niebe - Temoin,
    Sotoumon_diff = Sotoumon - Temoin
  )

GP_heatmap <- GP_diff %>%
  select(Genus, Aloga_diff, Mixte_diff, Niebe_diff, Sotoumon_diff) %>%
  pivot_longer(
    cols = -Genus,
    names_to = "Traitement",
    values_to = "Difference"
  )

ggplot(GP_heatmap,
       aes(x = Traitement, y = Genus, fill = Difference)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(Difference, 1)), size = 3) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  labs(title = "Variation des genres bactériens (GP) vs témoin") +
  theme_minimal()

