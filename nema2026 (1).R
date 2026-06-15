library(dada2); library(ShortRead); library(ggplot2); library(dplyr); library(rBLAST)
library(tidyr); library(stringr); library(readr); library(pheatmap); library(tidyverse)
library(tibble); library(phyloseq); library(Biostrings); library(DESeq2); library(FUNGuildR)
library(UpSetR); library(scales)

  --------------
  # Cutadapt
  --------------
path_raw <- "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/"
fnFs <- sort(list.files(path_raw, pattern = "_R1_001.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path_raw, pattern = "_R2_001.fastq.gz", full.names = TRUE))

path <- file.path(path_raw, "Nema_pipe")
dir.create(path, showWarnings = FALSE)


#  Trimming

cutadapt <- "/usr/bin/cutadapt"
FWD <- "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGGACCCGTCTTGAAACACGGA"
REV <- "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGCGAAGGAACCAGCTACTA"

path.cut <- file.path(path, "cutadapt")
dir.create(path.cut, showWarnings = FALSE)
fnFs.cut <- file.path(path.cut, basename(fnFs))
fnRs.cut <- file.path(path.cut, basename(fnRs))

FWD.RC <- dada2:::rc(FWD)
REV.RC <- dada2:::rc(REV)

for(i in seq_along(fnFs)){
  R1.flags <- paste("-g", FWD, "-a", REV.RC)
  R2.flags <- paste("-G", REV, "-A", FWD.RC)
  system2(cutadapt, args=c(R1.flags, R2.flags, "-n 2", "--minimum-length 50",
                           "-o", fnFs.cut[i], "-p", fnRs.cut[i],
                           fnFs[i], fnRs[i]))
}


  ---------------
  # DADA2
  ---------------
filt_path <- file.path(path, "filtered")
dir.create(filt_path, showWarnings = FALSE)
filtFs <- file.path(filt_path, basename(fnFs.cut))
filtRs <- file.path(filt_path, basename(fnRs.cut))

filterAndTrim(fnFs.cut, filtFs, fnRs.cut, filtRs, 
              truncLen = c(230, 200),    
              maxN = 0, maxEE = c(2,2),  
              truncQ = 2, minLen = 50,
              rm.phix = TRUE, multithread = TRUE)

#  Apprentissage des erreurs

set.seed(100)
subsetFs <- filtFs[1:3]


# learnErrors rapide
errF <- learnErrors(subsetFs, nbases=1e7, multithread=TRUE)
errR <- learnErrors(filtRs[1:3], nbases=1e7, multithread=TRUE)

# Visualiser modèle d'erreurs
plotErrors(errF, nominalQ=TRUE)
plotErrors(errR, nominalQ=TRUE)

#  Dereplication pour regrouper se identique
derepFs <- derepFastq(filtFs, verbose=TRUE)
derepRs <- derepFastq(filtRs, verbose=TRUE)
names(derepFs) <- sapply(strsplit(basename(filtFs), "_"), `[`, 1)
names(derepRs) <- sapply(strsplit(basename(filtRs), "_"), `[`, 1)

# DADA (inférence ASV) prends que vrai seq et pas les bruit
dadaFs <- dada(derepFs, err=errF, pool="pseudo", multithread=TRUE)
dadaRs <- dada(derepRs, err=errR, pool="pseudo", multithread=TRUE)

#  Merge pairs
mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose=TRUE)

#  Table de séquences
seqtab <- makeSequenceTable(mergers)

# Suppression des chimères
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE)
cat("Nombre d'ASV après suppression des chimères:", ncol(seqtab.nochim), "\n")

# Export FASTA ASV
asv_seqs <- colnames(seqtab.nochim)
asv_ids <- paste0("ASV", seq_along(asv_seqs))

fasta_lines <- c(rbind(paste0(">", asv_ids), asv_seqs))
writeLines(fasta_lines, file.path(path, "ASV.fasta"))

# Table longue ASV × sample
asv_tab <- as.data.frame(seqtab.nochim)
asv_tab$SampleID <- rownames(asv_tab)

asv_long <- pivot_longer(asv_tab,
                         cols = -SampleID,
                         names_to = "ASV_seq",
                         values_to = "Abundance") %>%
  filter(Abundance > 0)

write_tsv(asv_long, file.path(path, "ASV_table_long.tsv"))

#  Dictionnaire ASV_id
asv_dict <- data.frame(
  ASV_seq = colnames(seqtab.nochim),
  ASV_id = paste0("ASV", seq_along(colnames(seqtab.nochim)))
)

asv_long_num <- asv_long %>%
  left_join(asv_dict, by = "ASV_seq") %>%
  select(SampleID, ASV_id, Abundance)


  ---------------
  # BLAST
  ---------------

#dans bash
'''
blastn -query /home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/Nema_pipe/ASV.fasta \
-db /home/pmmf/blastdb/nematoda_28S_ncbi_db \
-out /home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/Nema_pipe/ASV_blast.txt \
-outfmt "6 qseqid sseqid pident length mismatch gapopen evalue bitscore staxids sscinames stitle" \
-max_target_seqs 1 -perc_identity 90'''

# Import BLAST
blast <- read_tsv(
  file.path(path, "ASV_blast.txt"),
  col_names = c("ASV_id","sseqid","pident","length","mismatch","gapopen",
                "evalue","bitscore","staxids","sscinames","stitle")
)

# Garde le meilleur hit par ASV
blast <- blast %>%
  group_by(ASV_id) %>%
  slice_max(order_by = bitscore, n = 1, with_ties = FALSE) %>%
  ungroup()

# Fusion ASV + BLAST

merged <- left_join(asv_long_num, blast, by = "ASV_id")

# Table finale avec Taxonomie
merged_final <- merged %>%
  select(SampleID, ASV_id, Abundance, Taxonomie = stitle)

# Extraire le Genre
merged_final <- merged_final %>%
  mutate(Genre = sub("^\\S+\\s+(\\w+).*", "\\1", Taxonomie))
write.csv(merged_final, "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/Nema_pipe/merged_final.csv", row.names = FALSE)

# Matrice genres × sample
genre_sample <- merged_final %>%
  group_by(SampleID, Genre) %>%
  summarise(Reads = sum(Abundance), .groups = "drop") %>%
  pivot_wider(names_from = Genre, values_from = Reads, values_fill = 0)

# Filtrer échantillons <100 reads
reads_par_echantillon <- rowSums(genre_sample[, -1])
genre_sample_clean <- genre_sample[reads_par_echantillon >= 100, ]

write_tsv(genre_sample_clean, file.path(path, "Genres_par_sample_filtre.tsv"))

  ---------------
  # Normalisation
  ---------------
count_matrix <- t(as.matrix(genre_sample_clean[, -1]))
colnames(count_matrix) <- genre_sample_clean$SampleID

dds <- DESeqDataSetFromMatrix(countData = count_matrix,
                              colData = data.frame(row.names = colnames(count_matrix)),
                              design = ~1)

dds <- estimateSizeFactors(dds)
normalized_counts <- counts(dds, normalized = TRUE)


# ----------------------------------------------------------
#  NemaGuild
# ----------------------------------------------------------

NemaGuild <- get_nemaguild_db()
write.csv(NemaGuild, file.path(path, "NemaGuild.csv"), row.names = FALSE)

# Préparer table ASV + Genre pour NemaGuild
blast_nema <- merged_final %>%
  select(ASV_id, Genre) %>%
  mutate(Genre = gsub(" sp.*", "", Genre),
         Genre = trimws(Genre))

nema_res <- nemaguild_assign(blast_nema, db = NemaGuild, tax_col = "Genre")

# Nettoyage : retirer les NA
nema_res_unique <- merged %>%
  select(SampleID, ASV_id) %>%
  left_join(nema_res, by = "ASV_id") %>%
  filter(!is.na(trophicMode) & !is.na(guild)) %>%
  group_by(SampleID, ASV_id) %>%
  summarise(
    trophicMode = paste(unique(trophicMode), collapse = "; "),
    guild       = paste(unique(guild), collapse = "; "),
    .groups = "drop"
  )

# Fusion propre
tax_guild <- merged %>%
  left_join(nema_res_unique, by = "ASV_id")

#  Nettoyer SampleID : prendre toujours SampleID.x comme référence
tax_guild <- tax_guild %>%
  rename(SampleID = SampleID.x)  # renommer pour simplifier

# Extraire Genre depuis stitle (BLAST)
tax_guild <- tax_guild %>%
  mutate(Genre = sub("^\\S+\\s+(\\w+).*", "\\1", stitle)) %>%
  mutate(Genre = gsub(" sp.*", "", Genre),   # enlever 'sp.'
         Genre = trimws(Genre))              # enlever espaces
write.csv(tax_guild, "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/Nema_pipe/tax_guild.csv", row.names = FALSE)

# Table trophic_table_clean
tax_guild_clean <- tax_guild %>%
  filter(!is.na(trophicMode)) %>%
  separate_rows(trophicMode, sep = ";") %>%
  mutate(TrophicGroup = trimws(trophicMode)) %>%
  select(ASV_id, SampleID, Genre, TrophicGroup, Abundance)

tax_guild_clean <- unique(tax_guild_clean)

write.csv(tax_guild_clean, "/home/pmmf/bananier2025/Bananier-35107193/FASTQ_Generation_2024-11-30_21_41_01Z-56334611/D2A/Nematodes/Nema_pipe/tax_guild_clean.csv", row.names = FALSE)



#genre et troph

genre_groupe <- tax_guild_clean %>%
  distinct(TrophicGroup, Genre) %>%
  group_by(TrophicGroup) %>%
  summarise(Genres = paste(Genre, collapse = ", "))

trophic_table_clean <- tax_guild_clean %>%
  group_by(SampleID, TrophicGroup) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop")

# Nombre de genres par groupe fonctionnel
genres_per_trophic <- tax_guild_clean %>%
  group_by(TrophicGroup) %>%
  summarise(Nb_Genres = n_distinct(Genre), .groups = "drop") %>%
  arrange(desc(Nb_Genres))

#abondance des genres par trophic
genre_trophic_table <- tax_guild_clean %>%
  group_by(SampleID, Genre, TrophicGroup) %>%
  summarise(Abundance_genre = sum(Abundance), .groups = "drop")

write.csv(genre_trophic_table, "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/Nema_pipe/genre_trop_table.csv", row.names = FALSE)


#tableau avec 10 genres les plus abondant 
# 1. Trouver les 10 genres les plus abondants par échantillon
top10 <- tax_guild_clean %>%
  group_by(SampleID, Genre,TrophicGroup) %>%
  summarise(total_abundance = sum(Abundance), .groups = "drop") %>%
  group_by(SampleID) %>%
  slice_max(order_by = total_abundance, n = 10)
write.csv(top10, "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/Nema_pipe/tableau_final_nema.csv", row.names = FALSE)

  

-------------
  #GRAPH  
-------------

# Remplacer SampleID.x par juste le numéro (ex: 1 au lieu de 1-D2A)
top10_graph <- top10 %>%
  mutate(SampleID = str_remove(SampleID, "-D2A"))

# Compter combien de fois chaque TrophicGroup apparaît par échantillon
trophic_count <- top10_graph %>%
  group_by(SampleID, TrophicGroup) %>%
  summarise(Nb_Occurrences = n(), .groups = "drop")  # nb de genres = nb de lignes pour ce trophic group


genre_sample_clean <- genre_sample_clean %>%
  select(-`NA`)

# 2. Remplacer les NA par 0
genre_sample_clean[is.na(genre_sample_clean)] <- 0

# Passer genre_sample_clean en format long
genre_sample_long <- genre_sample_clean %>%
  pivot_longer(
    cols = -SampleID,      
    names_to = "Genre",     
    values_to = "Reads"     
  )

top10_genres <- genre_sample_long %>%
  group_by(SampleID) %>%
  slice_max(order_by = Reads, n = 10) %>%
  ungroup()

# Calculer la proportion en pourcentage
top10_genres <- top10_genres %>%
  group_by(SampleID) %>%
  mutate(Proportion = Reads / sum(Reads) * 100) %>%
  ungroup()
write.table(top10_genres, 
            "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/Top_10_prop.csv", 
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(top10, 
            "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/Top_10_abond.csv", 
            sep = "\t", row.names = FALSE, quote = FALSE)

# Calculer pourcentage par échantillon
genre_sample_pct <- genre_sample_clean %>%
  rowwise() %>%
  mutate(
    TotalReads = sum(c_across(-SampleID)),   # somme de tous les genres pour cet échantillon
    across(-SampleID, ~ .x / TotalReads * 100) # convertir chaque genre en %
  ) %>%
  ungroup() %>%
  select(-TotalReads)
write.csv(genre_sample_pct, "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/Nema_pipe/abondance relative genre")

# Graphique barres empilées
ggplot(top10_genres, aes(x = SampleID, y = Proportion, fill = Genre)) +
  geom_bar(stat = "identity") +
  labs(
    title = "Abondance relative des 10 genres les plus abondants par échantillon",
    x = "Échantillon",
    y = "Proportion (%)",
    fill = "Genre"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 20))


# Barplot empilé : chaque barre = un échantillon, segments = nombre de genres par TrophicGroup
ggplot(trophic_count, aes(x = factor(SampleID), y = Nb_Occurrences, fill = TrophicGroup)) +
  geom_bar(stat = "identity") +
  labs(
    title = "Nombre de groupe trophique (top10) par échantillon",
    x = "Échantillon",
    y = "Nombre de genres",
    fill = "Groupe trophique"
  ) +
  theme_minimal() +
  theme(text = element_text(size = 14))


#prepa upset

### Transformer en présence / absence
genre_pa <- genre_sample %>%
  column_to_rownames("SampleID") %>%
  mutate_all(~ ifelse(. > 0, 1, 0))

###Format pour UpSet
genre_pa_t <- as.data.frame(t(genre_pa))

###UpSet plot
upset(
  genre_pa_t,
  nsets = 30,           # nombre d’échantillons
  nintersects = 140,     # nombre d’intersections affichées
  order.by = "freq"     # trier par fréquence
)

#faire tableau echan nbr genre et genre

# Ajouter colonne Genre
genre_pa_t$Genre <- rownames(genre_pa_t)

# Passer en format long
genre_long <- genre_pa_t %>%
  pivot_longer(-Genre, names_to = "SampleID", values_to = "Present") %>%
  filter(Present == 1)

write.csv(genre_long,'/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/Nema_pipe/genre_long.csv')
combinaisons <- genre_long %>%
  group_by(Genre) %>%
  summarise(
    Combination = paste(sort(SampleID), collapse = ","),
    .groups = "drop"
  )

table_upset <- combinaisons %>%
  group_by(Combination) %>%
  summarise(
    Nb_Genres = n(),
    Genres = paste(Genre, collapse = ", "),
    .groups = "drop"
  ) %>%
  arrange(desc(Nb_Genres))

write.csv(table_upset, "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/Nema_pipe/table_upset.csv")




#group trop par culture
genre_trophic_table<- genre_trophic_table %>%
  mutate(
    SampleID = str_remove(SampleID, "-.*")
  )

meta_data <- bind_rows(AO_file, GP_file) %>%
  rename(SampleID = Sample)

data_full <- genre_trophic_table %>%
  inner_join(meta_data, by = "SampleID")

genres_communs <- all_genres %>%
  filter(Status == "Commun") %>%
  pull(Genre)

data_full <- data_full %>%
  filter(Genre %in% genres_communs)


table_AO <- data_full %>%
  filter(Site == "AO") %>%
  group_by(SampleID) %>%
  summarise(
    Genres = paste(sort(unique(Genre)), collapse = ", "),
    Nb_Genres = n_distinct(Genre),
    .groups = "drop"
  ) %>%
  rename(Combination = SampleID) %>%
  arrange(desc(Nb_Genres))

table_GP <- data_full %>%
  filter(Site == "GP") %>%
  group_by(SampleID) %>%
  summarise(
    Genres = paste(sort(unique(Genre)), collapse = ", "),
    Nb_Genres = n_distinct(Genre),
    .groups = "drop"
  ) %>%
  rename(Combination = SampleID) %>%
  arrange(desc(Nb_Genres))

write.table(table_AO, 
            "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/table_AO.csv", 
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(table_GP, 
            "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/table_GP.csv", 
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data_full, 
            "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/data_full.csv", 
            sep = "\t", row.names = FALSE, quote = FALSE)

top10_site <- data_full %>%
  filter(!is.na(Genre)) %>%
  
  # 1. Abondance par genre / échantillon / site
  group_by(Site, SampleID, Genre) %>%
  summarise(abondance = sum(Abundance_genre, na.rm = TRUE), .groups = "drop") %>%
  
  # 2. Top 10 PAR ÉCHANTILLON (important)
  group_by(Site, SampleID) %>%
  arrange(desc(abondance), .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  
  # 3. Transformation en %
  mutate(pourcentage = abondance / sum(abondance) * 100) %>%
  ungroup()

ggplot(top10_site, aes(x = SampleID, y = pourcentage, fill = Genre)) +
  geom_bar(stat = "identity") +
  facet_wrap(~Site, scales = "free_x") +
  labs(
    title = "Top 10 genres par échantillon et par site",
    x = "Échantillon",
    y = "Abondance (%)",
    fill = "Genre"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

genre_long <- genre_long %>%
  inner_join(Variete_file, by = c("SampleID" = "Sample"))



#graph groupe troph par site

top10_site_trophic <- top10_site %>%
  left_join(
    data_full %>%
      select(SampleID, Genre, TrophicGroup),
    by = c("SampleID", "Genre")
  )

ggplot(top10_site_trophic,
       aes(x = factor(SampleID),
           y = pourcentage,
           fill = TrophicGroup)) +
  
  geom_bar(stat = "identity") +
  
  facet_wrap(~Site, scales = "free_x") +
  
  labs(
    title = "Groupes trophiques des top 10 genres",
    x = "Échantillon",
    y = "Pourcentage (%)",
    fill = "Groupe trophique"
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )


#----------
# suite
#----------

library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(ggplot2)
library(tibble)
library(openxlsx)


# Fichiers
nema_file <- "C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/nema/table/tableau_final_nema.xlsx"
variete_file <- "C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/variété.xlsx"
genre_long <- "C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/nema/table/genre_long.xlsx"

# Lecture
tableau_nema_final <- read_excel(nema_file)
variete <- read_excel(variete_file)
genre_long <- read_excel(genre_long)

# Nettoyage variété
variete <- variete %>%
  mutate(
    Sample = as.character(Sample),
    Traet = ifelse(Traet == "Monoculture", "Aloga", Traet)
  )

# Nettoyage nématodes
tableau_nema_final <- tableau_nema_final %>%
  mutate(
    Sample = str_trim(as.character(Sample)),
    Sample = str_remove(Sample, "-.*")
  )

genre_long <- genre_long %>%
  mutate(
    Sample = str_trim(as.character(Sample)),
    Sample = str_remove(Sample, "-.*")
  )

# Join
genre <- genre_long %>%
  inner_join(variete, by = "Sample")

AO <- genre %>%
  filter(Site == "AO")

GP <- genre %>%
  filter(Site == "GP")

library(ggVennDiagram)

# Extraire les genres uniques par site
genres_AO <- AO %>% pull(Genre) %>% unique()
genres_GP <- GP %>% pull(Genre) %>% unique()

# Créer une liste nommée pour le Venn
venn_list <- list(
  AO = genres_AO,
  GP = genres_GP
)

ggVennDiagram(venn_list, label = "both") +
  scale_fill_gradient(low = "white", high = "lightblue") +
  theme(legend.position = "none") +
  ggtitle("Genres de nématodes partagés entre AO et GP")

# Tableau présence/absence des genres par site
table_genres_sites <- genre %>%
  select(Genre, Site) %>%
  distinct() %>%                 # Retire les doublons
  mutate(present = 1) %>%        # Marque la présence
  pivot_wider(
    names_from = Site,
    values_from = present,
    values_fill = 0              # Remplit les absences par 0
  )
write.xlsx(table_genres_sites,
           file = "C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/nema/table/table_genres_par_site.xlsx",
           rowNames = FALSE)


# Extraire les genres uniques pour chaque traitement
genres_Aloga <- genre %>% filter(Traet == "Aloga") %>% pull(Genre) %>% unique()
genres_Sotoumon <- genre %>% filter(Traet == "Sotoumon") %>% pull(Genre) %>% unique()
genres_Mixte <- genre %>% filter(Traet == "Mixte") %>% pull(Genre) %>% unique()

# Créer la liste pour le Venn
venn_traitements <- list(
  Aloga = genres_Aloga,
  Sotoumon = genres_Sotoumon,
  Mixte = genres_Mixte
)
ggVennDiagram(venn_traitements, label = "both") +
  scale_fill_gradient(low = "white", high = "lightblue") +
  theme(legend.position = "none") +
  ggtitle("Genres de nématodes partagés entre Aloga, Sotoumon et Mixte")



table_genres_3 <- genre %>%
  filter(Traet %in% c("Aloga", "Sotoumon", "Mixte")) %>%
  select(Genre, Traet) %>%
  distinct() %>%
  mutate(present = 1) %>%
  pivot_wider(
    names_from = Traet,
    values_from = present,
    values_fill = 0
  )
write.xlsx(table_genres_3,
           file = "C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/nema/table/table_genres_par_variete.xlsx",
           rowNames = FALSE)


# Filtrer les cultures valides
cultures_valides <- c("Niebe", "Gingembre", "Taro")

# Extraire les genres uniques par culture
genres_Niebe <- genre %>% filter(Culture == "Niebe") %>% pull(Genre) %>% unique()
genres_Gingembre <- genre %>% filter(Culture == "Gingembre") %>% pull(Genre) %>% unique()
genres_Taro <- genre %>% filter(Culture == "Taro") %>% pull(Genre) %>% unique()

# Créer la liste pour le Venn
venn_cultures <- list(
  Niebe = genres_Niebe,
  Gingembre = genres_Gingembre,
  Taro = genres_Taro
)
ggVennDiagram(venn_cultures, label = "both") +
  scale_fill_gradient(low = "white", high = "lightblue") +
  theme(legend.position = "none") +
  ggtitle("Genres de nématodes partagés selon les cultures")

table_genres_culture <- genre %>%
  filter(Culture %in% c("Niebe", "Gingembre", "Taro")) %>%
  select(Genre, Culture) %>%
  distinct() %>%
  mutate(present = 1) %>%
  pivot_wider(
    names_from = Culture,
    values_from = present,
    values_fill = 0
  )
write.xlsx(table_genres_culture,
           file = "C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/nema/table/table_genres_par_culture.xlsx",
           rowNames = FALSE)

nema_join <- tableau_nema_final %>%
  inner_join(variete, by = "Sample")

AO <- nema_join %>%
  filter(Site == "AO")

GP <- nema_join %>%
  filter(Site == "GP")

AO_abondance <- AO %>%
  group_by(Traet, Genre) %>%
  summarise(total_abondance = sum(total_abundance), .groups = "drop")

AO_rel <- AO_abondance %>%
  group_by(Traet) %>%
  mutate(pourcentage = total_abondance / sum(total_abondance) * 100) %>%
  ungroup()

AO_wide <- AO_rel %>%
  select(Genre, Traet, pourcentage) %>%
  pivot_wider(
    names_from = Traet,
    values_from = pourcentage,
    values_fill = 0
  )
AO_diff <- AO_wide %>%
  mutate(
    Aloga_diff = Aloga - Temoin,
    Taro_diff = Taro - Temoin,
    Gingembre_diff = Gingembre - Temoin
  )

AO_heatmap <- AO_diff %>%
  select(Genre, Aloga_diff, Taro_diff, Gingembre_diff) %>%
  pivot_longer(
    cols = -Genre,
    names_to = "Traitement",
    values_to = "Difference"
  )
ggplot(AO_heatmap,
       aes(x = Traitement, y = Genre, fill = Difference)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(Difference, 1)), size = 3) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0
  ) +
  theme_minimal()


GP_abondance <- GP %>%
  group_by(Traet, Genre) %>%
  summarise(total_abondance = sum(total_abundance), .groups = "drop")

GP_rel <- GP_abondance %>%
  group_by(Traet) %>%
  mutate(pourcentage = total_abondance / sum(total_abondance) * 100) %>%
  ungroup()

GP_wide <- GP_rel %>%
  select(Genre, Traet, pourcentage) %>%
  pivot_wider(
    names_from = Traet,
    values_from = pourcentage,
    values_fill = 0
  )
GP_diff <- GP_wide %>%
  mutate(
    Aloga_diff = Aloga - Temoin,
    Niebe_diff = Niebe - Temoin,
    Sotoumon_diff = Sotoumon - Temoin,
    Mixte_diff = Mixte - Temoin
  )

GP_heatmap <- GP_diff %>%
  select(Genre, Aloga_diff, Niebe_diff, Sotoumon_diff, Mixte_diff) %>%
  pivot_longer(
    cols = -Genre,
    names_to = "Traitement",
    values_to = "Difference"
  )
ggplot(GP_heatmap,
       aes(x = Traitement, y = Genre, fill = Difference)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(Difference, 1)), size = 3) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0
  ) +
  theme_minimal()


#----------
# classer les genres par types nutritif
#-----------
AO_trophic <- AO %>%
  group_by(Traet, TrophicGroup) %>%
  summarise(
    total_abondance = sum(total_abundance),
    .groups = "drop"
  )


# Garder uniquement Herbivore et Animal Predator
pred_herb <- AO %>%
  filter(TrophicGroup %in% c("Herbivore", "Animal Preditor")) %>%
  group_by(Traet, TrophicGroup) %>%
  summarise(total_abondance = sum(total_abundance), .groups = "drop") %>%
  group_by(Traet) %>%
  mutate(pourcentage = total_abondance / sum(total_abondance) * 100) %>%
  ungroup()

ggplot(pred_herb,
       aes(x = Traet,
           y = pourcentage,
           fill = TrophicGroup)) +
  geom_bar(stat = "identity") +
  labs(
    x = "Traitement",
    y = "Pourcentage (Herbivore + Prédateur = 100%)",
    fill = "Groupe trophique"
  ) +
  theme_minimal()



GP_trophic <- GP %>%
  group_by(Traet, TrophicGroup) %>%
  summarise(
    total_abondance = sum(total_abundance),
    .groups = "drop"
  )

# Garder uniquement Herbivore et Animal Predator
pred_herb <- GP %>%
  filter(TrophicGroup %in% c("Herbivore", "Animal Preditor")) %>%
  group_by(Traet, TrophicGroup) %>%
  summarise(total_abondance = sum(total_abundance), .groups = "drop") %>%
  group_by(Traet) %>%
  mutate(pourcentage = total_abondance / sum(total_abondance) * 100) %>%
  ungroup()

ggplot(pred_herb,
       aes(x = Traet,
           y = pourcentage,
           fill = TrophicGroup)) +
  geom_bar(stat = "identity") +
  labs(
    x = "Traitement",
    y = "Pourcentage (Herbivore + Prédateur = 100%)",
    fill = "Groupe trophique"
  ) +
  theme_minimal()


AO_HP <- AO_trophic_rel %>%
  filter(TrophicGroup %in% c("Herbivore", "Animal Preditor"))

ggplot(AO_HP,
       aes(x = Traet,
           y = pourcentage,
           fill = TrophicGroup)) +
  geom_bar(stat = "identity") +
  theme_minimal()

GP_HP <- GP_trophic_rel %>%
  filter(TrophicGroup %in% c("Herbivore", "Animal Preditor"))

ggplot(GP_HP,
       aes(x = Traet,
           y = pourcentage,
           fill = TrophicGroup)) +
  geom_bar(stat = "identity") +
  theme_minimal()

#faire pcoa
library(vegan)

# matrice abondance
AO_matrix <- AO %>%
  select(Sample, Genre, total_abundance) %>%
  pivot_wider(
    names_from = Genre,
    values_from = total_abundance,
    values_fill = 0
  )

AO_mat <- AO_matrix %>%
  column_to_rownames("Sample")

AO_dist <- vegdist(AO_mat, method = "bray")

AO_pcoa <- cmdscale(AO_dist,
                    eig = TRUE,
                    k = 2)

AO_pcoa_df <- data.frame(
  Sample = rownames(AO_pcoa$points),
  Axis1 = AO_pcoa$points[,1],
  Axis2 = AO_pcoa$points[,2]
)
AO_meta <- AO %>%
  select(Sample, Traet) %>%
  distinct()

AO_pcoa_df <- left_join(AO_pcoa_df,
                        AO_meta,
                        by = "Sample")

ggplot(AO_pcoa_df,
       aes(x = Axis1,
           y = Axis2,
           color = Traet)) +
  geom_point(size = 4) +
  theme_minimal() +
  labs(
    title = "PCoA des communautés de nématodes site AO",
    x = "Axe 1",
    y = "Axe 2"
  )


# matrice abondance
GP_matrix <- GP %>%
  select(Sample, Genre, total_abundance) %>%
  pivot_wider(
    names_from = Genre,
    values_from = total_abundance,
    values_fill = 0
  )

# transformation en matrice
GP_mat <- as.data.frame(GP_matrix)

rownames(GP_mat) <- GP_mat$Sample

GP_mat$Sample <- NULL

# distance Bray-Curtis
GP_dist <- vegdist(GP_mat, method = "bray")

# PCoA
GP_pcoa <- cmdscale(GP_dist,
                    eig = TRUE,
                    k = 2)

# dataframe
GP_pcoa_df <- data.frame(
  Sample = rownames(GP_pcoa$points),
  Axis1 = GP_pcoa$points[,1],
  Axis2 = GP_pcoa$points[,2]
)

# ajout traitements
GP_meta <- GP %>%
  select(Sample, Traet) %>%
  distinct()

GP_pcoa_df <- left_join(GP_pcoa_df,
                        GP_meta,
                        by = "Sample")

# graphique
ggplot(GP_pcoa_df,
       aes(x = Axis1,
           y = Axis2,
           color = Traet)) +
  geom_point(size = 4) +
  theme_minimal() +
  labs(
    title = "PCoA des communautés de nématodes - GP",
    x = "Axe 1",
    y = "Axe 2"
  )




