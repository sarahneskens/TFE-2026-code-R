library(dada2)
library(ShortRead)
library(ggplot2)
library(dplyr)
library(rBLAST)
library(tidyr)
library(stringr)
library(readr)
library(phyloseq)
library(pheatmap)
library(tidyverse)
library(tibble)
library(readxl)
library(scales)
library(ggVennDiagram)

# ------------------------------
# Chemins des fichiers
# ------------------------------
path_raw <- "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/ITS/"
fnFs <- sort(list.files(path_raw, pattern = "_R1_001.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path_raw, pattern = "_R2_001.fastq.gz", full.names = TRUE))

path <- file.path(path_raw, "ITS_pipe")
dir.create(path, showWarnings = FALSE)


# ------------------------------
#  Trimming (cutadapt)
# ------------------------------
cutadapt <- "/usr/bin/cutadapt"
FWD <- "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGAHCGATGAAGAACRYAG"
REV <- "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGTCCTCCGCTTATTGATATGC"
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

# ------------------------------
#  Filtrage
# ------------------------------
filt_path <- file.path(path, "filtered")
dir.create(filt_path, showWarnings = FALSE)
filtFs <- file.path(filt_path, basename(fnFs.cut))
filtRs <- file.path(filt_path, basename(fnRs.cut))

filterAndTrim(fnFs.cut, filtFs, fnRs.cut, filtRs, 
              truncLen = c(230, 200),    
              maxN = 0, maxEE = c(2,2),  
              truncQ = 2, minLen = 50,
              rm.phix = TRUE, multithread = TRUE)

# ------------------------------
#  Apprentissage des erreurs
# ------------------------------
set.seed(100)
subsetFs <- filtFs[1:3]

# learnErrors rapide
errF <- learnErrors(subsetFs, nbases=1e7, multithread=TRUE)
errR <- learnErrors(filtRs[1:3], nbases=1e7, multithread=TRUE)

# Visualiser modèle d'erreurs
plotErrors(errF, nominalQ=TRUE)
plotErrors(errR, nominalQ=TRUE)


# ------------------------------
#  Dereplication
# ------------------------------
derepFs <- derepFastq(filtFs, verbose=TRUE)
derepRs <- derepFastq(filtRs, verbose=TRUE)
names(derepFs) <- sapply(strsplit(basename(filtFs), "_"), `[`, 1)
names(derepRs) <- sapply(strsplit(basename(filtRs), "_"), `[`, 1)

# ------------------------------
# DADA (inférence ASV)
# ------------------------------
dadaFs <- dada(derepFs, err=errF, pool="pseudo", multithread=TRUE)
dadaRs <- dada(derepRs, err=errR, pool="pseudo", multithread=TRUE)
# ------------------------------
#  Merge pairs
# ------------------------------

mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose=TRUE)

#  Table de séquences
# ------------------------------
seqtab <- makeSequenceTable(mergers)

# Suppression des chimères
# ------------------------------
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE)
cat("Nombre d'ASV après suppression des chimères:", ncol(seqtab.nochim), "\n")

# ------------------------------
# Exporter les ASVs en FASTA
# ------------------------------
asv_seqs <- colnames(seqtab.nochim)
asv_dna <- DNAStringSet(asv_seqs)
names(asv_dna) <- paste0("ASV", seq_along(asv_seqs))
# ------------------------------
# Préparer BLAST local avec UNITE
# ------------------------------
db_path <- "/home/pmmf/Arganier-24155135/FASTQ_Generation_2023-06-04_22_22_23Z-38504475/ITS/ITS_pipe/UNITE_BLAST"
blast_db <- blast(db = db_path, type = "blastn")

# ------------------------------
# Lancer BLAST sur les ASVs
# ------------------------------
blast_results <- predict(
  blast_db,
  asv_dna,
  BLAST_args = "-max_target_seqs 5 -num_threads 20"
)


# ------------------------------
# Convertir en dataframe
# ------------------------------
blast_df <- as.data.frame(blast_results)

# ------------------------------
# Extraire genre et espèce depuis le header UNITE
blast_df <- blast_df %>%
  mutate(
    genus = str_extract(sseqid, "g__[^;|]*") %>% str_remove("g__"),
    species = str_extract(sseqid, "s__[^;|]*") %>% str_remove("s__")
  )

#supprime les doublons
blast_df_unique <- blast_df %>%
  distinct()  

# vérifier
cat("Nombre de lignes après suppression des doublons :", nrow(blast_df_unique), "\n")

write.table(blast_df, "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/ITS/taxo_complet.csv", sep="\t", row.names=FALSE, quote=FALSE)


############### NORMALISATION
library(DESeq2)
library(dplyr)

# ------------------------------
# Table des ASVs
# ------------------------------
# Vérifier dimensions de la table brute
dim(seqtab.nochim)  

# Transposer pour DESeq2 : ASVs en lignes, échantillons en colonnes
count_matrix <- t(seqtab.nochim)
dim(count_matrix)  

# Ajouter un pseudo-compte pour éviter les zéros partout
count_matrix <- count_matrix + 1

# S'assurer que c'est bien une matrice entière
count_matrix <- matrix(as.integer(count_matrix),
                       nrow = nrow(count_matrix),
                       ncol = ncol(count_matrix),
                       dimnames = list(rownames(t(seqtab.nochim)),
                                       colnames(t(seqtab.nochim))))

# Les noms des colonnes de count_matrix = noms des échantillons
sample_names <- colnames(count_matrix)

# Créer un sample_data minimal (DESeq2 a besoin d'au moins 1 colonne)
sample_data <- data.frame(
  sample = sample_names,
  row.names = sample_names
)


# ------------------------------
# Préparer les métadonnées
# ------------------------------
# Supprimer les doublons éventuels
sample_data_unique <- sample_data %>%
  distinct(sample, .keep_all = TRUE)

# Mettre les noms en rownames
rownames(sample_data_unique) <- sample_data_unique$sample

# ------------------------------
# Vérifier l'alignement des noms
# ------------------------------
if (!all(colnames(count_matrix) == rownames(sample_data_unique))) {
  stop("Erreur : les noms des colonnes de count_matrix et des lignes de sample_data_unique ne correspondent pas.")
}

# ------------------------------
# Créer l'objet DESeq2
# ------------------------------
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_data_unique,
  design = ~ 1  # pas de condition spécifique
)

# ------------------------------
# Filtrer les ASVs très peu exprimés
# ------------------------------
# Garder les ASVs avec au moins 10 reads au total
keep_asv <- rowSums(counts(dds)) >= 10
dds <- dds[keep_asv, ]

# ------------------------------
# Normalisation des counts
# ------------------------------
dds <- estimateSizeFactors(dds)  # normalisation standard avec pseudo-compte
norm_counts <- counts(dds, normalized = TRUE)

# 1) Créer table taxonomie simple (utilise blast_df, pas blast_best)
tax_table <- blast_df %>%
  select(qseqid, genus, species) %>%
  distinct()

# 2) Créer correspondance ASV_ID(numéroté) ↔ sequence
n_asvs <- nrow(norm_counts)
asv_table <- data.frame(
  ASV_ID = paste0("ASV", 1:n_asvs),           
  sequence = rownames(norm_counts),           
  stringsAsFactors = FALSE
)

# 3) norm_counts → long avec sequence
norm_long <- as.data.frame(norm_counts) %>%
  tibble::rownames_to_column(var = "sequence") %>%  
  pivot_longer(cols = -sequence, names_to = "sample", values_to = "norm_counts")

# 4) FUSION : sequence → ASV_ID → taxonomie
final_table <- norm_long %>%
  left_join(asv_table, by = "sequence") %>%          
  left_join(tax_table, by = c("ASV_ID" = "qseqid"))  


# 6) Exporter
write.table(final_table, 
            "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/ITS/genre_species.csv", 
            sep = "\t", row.names = FALSE, quote = FALSE)

#-----------------------
# Funguild
#----------------------

library(FUNGuildR)
funguild_db <- get_funguild_db()  


# Assigner les guildes à partir de la base téléchargée
final_table_fg <- funguild_assign(final_table, 
                                  db = funguild_db, 
                                  tax_col = "genus")

write.table(final_table_fg, 
            "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/ITS/table_funguild", 
            sep = "\t", row.names = FALSE, quote = FALSE)

#extraire echan genre species trophic
table_final_its <- final_table_fg %>%
  select(sample, genus, species, trophicMode)


# Calculer l'abondance totale par genre et par échantillon
genre_abond <- final_table_fg %>%
  filter(!is.na(genus)) %>%  
  group_by(sample, genus) %>%
  summarise(abondance_genre = sum(norm_counts), .groups = "drop")

# Calculer l'abondance totale par genre et par échantillon
species_abond <- final_table_fg %>%
  filter(!is.na(species)) %>%  
  group_by(sample, species) %>%
  summarise(abondance_species = sum(norm_counts), .groups = "drop")

# Fusionner avec table_final_its
table_final_its <- final_table_fg %>%
  select(sample, genus, species, trophicMode) %>%
  left_join(genre_abond, by = c("sample", "genus")) %>%
  left_join(species_abond, by = c("sample", "species")) %>%
  # Extraire le numéro de l'échantillon pour tri naturel
  mutate(sample_num = as.numeric(str_extract(sample, "^[0-9]+"))) %>%
  # Trier par numéro
  arrange(sample_num) %>%
  # Supprimer la colonne temporaire
  select(-sample_num)

write.table(table_final_its, 
            "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/ITS/table_complet_its.csv", 
            sep = "\t", row.names = FALSE, quote = FALSE)



#10 genre les plus abondant par echan
top10_genres <- genre_abond %>%
  group_by(sample) %>%
  arrange(desc(abondance_genre), .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  ungroup()

# Tableau final simplifié (sans espèces)
table_final_its_top10 <- top10_genres %>%
  left_join(
    final_table_fg %>%
      select(sample, genus, trophicMode) %>%
      distinct(),
    by = c("sample", "genus")
  )
  
write.table(table_final_its_top10, 
            "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/ITS/table_complet_its_top10.csv", 
            sep = "\t", row.names = FALSE, quote = FALSE)

write.table(top10_genres, 
            "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/ITS/top10_genre.csv", 
            sep = "\t", row.names = FALSE, quote = FALSE)
  
#---------------------
# graph
#---------------------
# 1. Abondance des GROUPES TROPHIQES par échantillon
abond_echan_groupes <- final_table_fg %>%
  filter(!is.na(trophicMode)) %>%
  group_by(sample, trophicMode) %>%
  summarise(abondance = sum(norm_counts), .groups = "drop") %>%
  group_by(sample) %>%
  mutate(pourcentage = (abondance / sum(abondance)) * 100)


# 2. GRAPHIQUE IDENTIQUE : échantillons en X, abondance → DROITE, groupes en couleurs
ggplot(abond_echan_groupes, 
       aes(x = sample, y = pourcentage, fill = trophicMode)) +
  geom_col(width = 0.8) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Échantillons", 
       y = "Abondance (%)",
       title = "Abondance des modes trophiques par échantillon",
       fill = "Groupe trophique") +
  theme_minimal() +
  theme(legend.position = "bottom")



# Top 10 genres par échantillon en %
abond_echan_genres <- genre_abond %>%
  group_by(sample) %>%
  arrange(desc(abondance_genre), .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  ungroup() %>%
  group_by(sample) %>%
  mutate(pourcentage = (abondance_genre / sum(abondance_genre)) * 100)


abond_echan_genres_site <- abond_echan_genres %>%
  left_join(
    data_full_its %>% 
      select(sample, Site) %>% 
      distinct(),
    by = "sample"
  )


library(RColorBrewer)

n_genres <- length(unique(abond_echan_genres_site$genus))
my_colors <- colorRampPalette(brewer.pal(8, "Set2"))(n_genres)

ggplot(abond_echan_genres_site,
       aes(x = factor(sample), y = pourcentage, fill = genus)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = my_colors) +
  facet_wrap(~ Site, scales = "free_x") +
  labs(
    title = "Top 10 des genres par échantillon et site",
    x = "Échantillon",
    y = "Abondance (%)",
    fill = "Genre"
  ) +
  theme_minimal() +
  theme(
    text = element_text(size = 12),
    axis.text.x = element_text(angle = 25, hjust = 1),
    legend.position = "bottom"
  )

#ajout des group troph
abond_echan_genres_site <- abond_echan_genres %>%
  left_join(
    data_full_its %>%
      select(sample, Site, genus, trophicMode) %>%
      distinct(),
    by = c("sample", "genus")
  )

abond_troph_site <- abond_troph_site %>%
  filter(!is.na(trophicMode))


abond_troph_site_100 <- abond_troph_site %>%
  group_by(sample, Site) %>%
  mutate(pourcentage_100 = pourcentage / sum(pourcentage) * 100) %>%
  ungroup()

ggplot(abond_troph_site_100,
       aes(x = factor(sample), y = pourcentage_100, fill = trophicMode)) +
  geom_bar(stat = "identity") +
  facet_wrap(~ Site, scales = "free_x") +
  labs(
    title = "Groupes trophiques par échantillon et site (100%)",
    x = "Échantillon",
    y = "Abondance relative (%)",
    fill = "Mode trophique"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1),
    legend.position = "bottom"
  )



# -----------------------------
# 1. LECTURE DES FICHIERS AO / GP
# -----------------------------
AO_file <- read_excel("/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/D2A/Nema_pipe/AO.xlsx")
GP_file <- read_excel("/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/ITS/GP.xlsx")
Variete_file <- read_excel("/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/ITS/variété.xlsx")

#renomer mono en aloga
AO_file <- AO_file %>%
  mutate(Traet = ifelse(Traet == "Monoculture", "Aloga", Traet))

GP_file <- GP_file %>%
  mutate(Traet = ifelse(Traet == "Monoculture", "Aloga", Traet))

Variete_file <- Variete_file %>%
  mutate(Traet = ifelse(Traet == "Monoculture", "Aloga", Traet))

AO_file$Sample <- str_trim(as.character(AO_file$Sample))
GP_file$Sample <- str_trim(as.character(GP_file$Sample))
Variete_file$Sample <- str_trim(as.character(Variete_file$Sample))


genre_abond2 <- genre_abond %>%
  mutate(
    Sample = str_trim(as.character(sample)),
    Sample = str_remove(sample, "-.*"),
  )

write_csv(genre_abond2,"/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/ITS/ITS_pipe/graph/genre abond2.")
# 3. Garder uniquement les genres présents par site
AO_genres_its <- genre_abond2 %>%
  inner_join(AO_file, by = c("Sample" = "Sample")) %>%
  filter(!is.na(genus)) %>%
  distinct(genus) %>%
  pull(genus)

GP_genres_its <- genre_abond2 %>%
  inner_join(AO_file, by = c("Sample" = "Sample")) %>%
  filter(!is.na(genus)) %>%
  distinct(genus) %>%
  pull(genus)


all_genres_ITS <- bind_rows(
  data.frame(genus = AO_genres_its, AO = 1, GP = 0),
  data.frame(genus = GP_genres_its, AO = 0, GP = 1)
) %>%
  group_by(genus) %>%
  summarise(
    AO = max(AO),
    GP = max(GP),
    .groups = "drop"
  ) %>%
  mutate(
    Status = case_when(
      AO == 1 & GP == 1 ~ "Commun",
      AO == 1 & GP == 0 ~ "AO seulement",
      AO == 0 & GP == 1 ~ "GP seulement"
    )
  ) %>%
  arrange(Status, genus)

# 4. Venn
venn_list <- list(
  AO_ITS = unique(AO_genres_its),
  GP_ITS = unique(GP_genres_its)
)

ggVennDiagram(venn_list, label = "both") +
  scale_fill_gradient(low = "white", high = "lightblue") +
  theme(legend.position = "none") +
  ggtitle("Diagramme de Venn des genres ITS par site")


write.table(all_genres_ITS,
            "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/ITS/all_genre_ITS.csv", 
            sep = "\t", row.names = FALSE, quote = FALSE)



meta_data <- bind_rows(AO_file, GP_file) %>%
  rename(SampleID = Sample)

data_full_its <- table_final_its %>%
  mutate(SampleID = str_remove(sample, "-.*")) %>%
  inner_join(meta_data, by = "SampleID")
write_csv(data_full_its,"/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/ITS/ITS_pipe/data_full_its.csv")



trophic_prop_its <- data_full_its %>%
  group_by(Site, Traet, trophicMode) %>%
  summarise(
    Abundance = sum(abondance_species, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  
  # nettoyage AVANT calcul final des proportions
  mutate(
    trophicMode_clean = trophicMode %>%
      str_squish() %>%
      str_to_lower() %>%
      gsub("\\s*-\\s*", "-", .)
  ) %>%
  filter(
    !is.na(trophicMode_clean),
    trophicMode_clean != "",
    trophicMode_clean != "na"
  ) %>%
  
  # recalcul propre des proportions (IMPORTANT)
  group_by(Site, Traet) %>%
  mutate(
    Proportion = Abundance / sum(Abundance) * 100
  ) %>%
  ungroup() %>%
  
  mutate(
    trophicMode_clean = factor(trophicMode_clean)
  )

ggplot(
  trophic_prop_its %>% filter(Site == "AO"),
  aes(x = Traet, y = Proportion, fill = trophicMode_clean)
) +
  geom_bar(stat = "identity", width = 0.6) +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Groupes trophiques ITS - AO",
    x = "Culture",
    y = "Pourcentage (%)",
    fill = "Mode trophique"
  ) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggplot(
  trophic_prop_its %>% filter(Site == "GP"),
  aes(x = Traet, y = Proportion, fill = trophicMode_clean)
) +
  geom_bar(stat = "identity", width = 0.6) +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Groupes trophiques ITS - GP",
    x = "Culture",
    y = "Pourcentage (%)",
    fill = "Mode trophique"
  ) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))



# join propre
data_full_its2 <- data_full_its %>%
  left_join(
    Variete_file %>% select(Sample, Culture),
    by = c("SampleID" = "Sample")
  )
# 2. NETTOYAGE (IMPORTANT)
data_full_its2 <- data_full_its2 %>%
  filter(!is.na(Culture), !is.na(genus))

venn_culture_its <- data_full_its2 %>%
  filter(!is.na(Culture)) %>%
  split(.$Culture) %>%
  lapply(function(x) unique(x$genus))

ggVennDiagram(venn_culture_its) +
  scale_fill_gradient(low = "white", high = "steelblue") +
  theme(legend.position = "none")

top10_site <- data_full_its %>%
  filter(!is.na(genus)) %>%
  
  # 1. Abondance par genre / échantillon / site
  group_by(Site, sample, genus) %>%
  summarise(abondance = sum(abondance_genre, na.rm = TRUE), .groups = "drop") %>%
  
  # 2. Top 10 PAR ÉCHANTILLON (important)
  group_by(Site, sample) %>%
  arrange(desc(abondance), .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  
  # 3. Transformation en %
  mutate(pourcentage = abondance / sum(abondance) * 100) %>%
  ungroup()

ggplot(top10_site, aes(x = sample, y = pourcentage, fill = genus)) +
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

write.table(data_full_its,
            "/home/pmmf/bananier2026/FASTQ_Generation_03_18_2026_22_42_18-72476500/ITS/data_full_ITS.csv", 
            sep = "\t", row.names = FALSE, quote = FALSE)



#-----------
# suite
#-----------
library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(ggplot2)
library(tibble)

# Fichiers
variete_file <- "C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/variété.xlsx"

table_funguild <- read.delim(
  "E:/ITS/table_funguild",
  sep = "\t",
  header = TRUE
)

# Lecture
variete <- read_excel(variete_file)

# Nettoyage variété
variete <- variete %>%
  mutate(
    Sample = as.character(Sample),
    Traet = ifelse(Traet == "Monoculture", "Aloga", Traet)
  )

# Nettoyage 
library(dplyr)

table_funguild <- table_funguild %>%
  mutate(
    Sample = str_trim(as.character(sample)),
    Sample = str_remove(sample, "-.*")
  )
# Join
champi_join <- table_funguild %>%
  inner_join(variete, by = "Sample")

champi_join <- champi_join %>%
  select(
    Sample,
    norm_counts,
    genus,
    species,
    trophicMode,
    Site,
    `Bloc/rep`,
    Traet,
    Variété,
    Culture
  )

# Calculer l'abondance totale par genre et par échantillon
AO <- champi_join %>%
  filter(
    Site == "AO",
    !is.na(genus)
  ) %>%
  group_by(Sample, genus, trophicMode,Traet) %>%
  summarise(
    abondance_genre = sum(norm_counts),
    .groups = "drop"
  ) %>%
  group_by(Sample) %>%
  slice_max(abondance_genre, n = 10, with_ties = FALSE) %>%
  ungroup()

AO_abondance <- AO %>%
  group_by(Traet, genus) %>%
  summarise(total_abondance = sum(abondance_genre), .groups = "drop")

AO_rel <- AO_abondance %>%
  group_by(Traet) %>%
  mutate(pourcentage = total_abondance / sum(total_abondance) * 100) %>%
  ungroup()

AO_wide <- AO_rel %>%
  select(genus, Traet, pourcentage) %>%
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
  select(genus, Aloga_diff, Taro_diff, Gingembre_diff) %>%
  pivot_longer(
    cols = -genus,
    names_to = "Traitement",
    values_to = "Difference"
  )
ggplot(AO_heatmap,
       aes(x = Traitement, y = genus, fill = Difference)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(Difference, 1)), size = 3) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0
  ) +
  theme_minimal()



GP <- champi_join %>%
  filter(
    Site == "GP",
    !is.na(genus)
  ) %>%
  group_by(Sample, genus, trophicMode,Traet) %>%
  summarise(
    abondance_genre = sum(norm_counts),
    .groups = "drop"
  ) %>%
  group_by(Sample) %>%
  slice_max(abondance_genre, n = 10, with_ties = FALSE) %>%
  ungroup()

GP_abondance <- GP %>%
  group_by(Traet, genus) %>%
  summarise(total_abondance = sum(abondance_genre), .groups = "drop")

GP_rel <- GP_abondance %>%
  group_by(Traet) %>%
  mutate(pourcentage = total_abondance / sum(total_abondance) * 100) %>%
  ungroup()

GP_wide <- GP_rel %>%
  select(genus, Traet, pourcentage) %>%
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
  select(genus, Aloga_diff, Niebe_diff, Sotoumon_diff, Mixte_diff) %>%
  pivot_longer(
    cols = -genus,
    names_to = "Traitement",
    values_to = "Difference"
  )
ggplot(GP_heatmap,
       aes(x = Traitement, y = genus, fill = Difference)) +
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
  filter(!is.na(trophicMode)) %>%
  group_by(Traet, trophicMode) %>%
  summarise(
    total_abondance = sum(abondance_genre),
    .groups = "drop"
  )

AO_trophic_rel <- AO_trophic %>%
  group_by(Traet) %>%
  mutate(
    pourcentage = total_abondance / sum(total_abondance) * 100
  ) %>%
  ungroup()

AO_trophic_rel <- AO_trophic %>%
  group_by(Traet) %>%
  mutate(
    pourcentage = total_abondance / sum(total_abondance) * 100
  ) %>%
  ungroup()

ggplot(
  AO_trophic_rel,
  aes(
    x = Traet,
    y = pourcentage,
    fill = trophicMode
  )
) +
  geom_col() +
  labs(
    x = "Traitement",
    y = "Abondance relative (%)",
    fill = "Mode trophique",
    title = "Composition trophique des 10 genres dominants - AO"
  ) +
  theme_minimal()



#----------
# classer les genres par types nutritif
#-----------
GP_trophic <- GP %>%
  filter(!is.na(trophicMode)) %>%
  group_by(Traet, trophicMode) %>%
  summarise(
    total_abondance = sum(abondance_genre),
    .groups = "drop"
  )

GP_trophic_rel <- GP_trophic %>%
  group_by(Traet) %>%
  mutate(
    pourcentage = total_abondance / sum(total_abondance) * 100
  ) %>%
  ungroup()

GP_trophic_rel <- GP_trophic %>%
  group_by(Traet) %>%
  mutate(
    pourcentage = total_abondance / sum(total_abondance) * 100
  ) %>%
  ungroup()

ggplot(
  GP_trophic_rel,
  aes(
    x = Traet,
    y = pourcentage,
    fill = trophicMode
  )
) +
  geom_col() +
  labs(
    x = "Traitement",
    y = "Abondance relative (%)",
    fill = "Mode trophique",
    title = "Composition trophique des 10 genres dominants - GP"
  ) +
  theme_minimal()

