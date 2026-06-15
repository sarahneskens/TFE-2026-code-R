library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(ggplot2)
library(tibble)
library(openxlsx)
library(readr)

bact <- "C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/bact/table2/top10_complet.xlsx"
Nema <- "C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/nema/table/tableau_final_nema.xlsx"
champi <- "C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/ITS/table/table_complet_its_top10.xlsx"

bact <- read_excel(bact)
Nema <- read_excel(Nema)
champi <- read_excel(champi)

champi <- champi %>% rename(Sample = sample)


champi <- champi %>% rename(Genus = genus)
Nema  <- Nema  %>% rename(Genus = Genre)

champi <- champi %>%
  mutate(Sample = str_remove(Sample, "-.*"))

Nema <- Nema %>%
  mutate(Sample = str_remove(Sample, "-.*"))

bact_rank <- bact %>%
  mutate(Sample = as.character(Sample)) %>%
  group_by(Sample) %>%
  mutate(rank = row_number()) %>%
  ungroup()

champi_rank <- champi %>%
  mutate(Sample = as.character(Sample)) %>%
  group_by(Sample) %>%
  mutate(rank = row_number()) %>%
  ungroup()

nema_rank <- Nema %>%
  mutate(Sample = as.character(Sample)) %>%
  group_by(Sample) %>%
  mutate(rank = row_number()) %>%
  ungroup()


bact_champi <- full_join(
  bact_rank %>% select(Sample, rank,
                       bact_genus = Genus,
                       bact_abund = Reads),
  
  champi_rank %>% select(Sample, rank,
                         champi_genus = Genus,
                         champi_abund = abondance_genre),
  
  by = c("Sample", "rank")
) %>%
  arrange(Sample, rank)


bact_champi_nema <- full_join(
  bact_champi,
  nema_rank %>% select(Sample, rank,
                       nema_genus = Genus,
                       nema_abund = total_abundance),
  by = c("Sample", "rank")
) %>%
  arrange(Sample, rank)

bact_champi_nema_simple <- bact_champi_nema %>%
  select(Sample, bact_genus, champi_genus, nema_genus)

write.xlsx(bact_champi_nema_simple,"C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/assos/table/bact_champi_nema.xlsx")


#cooccurrence bact champi
bact_list <- bact_champi_nema_simple %>%
  select(Sample, bact_genus) %>%
  distinct()

champi_list <- bact_champi_nema_simple %>%
  select(Sample, champi_genus) %>%
  distinct()

nema_list <- bact_champi_nema_simple %>%
  select(Sample, nema_genus) %>%
  distinct()

#bact_champi
cooc_pairs <- bact_list %>%
  group_by(Sample) %>%
  summarise(
    pairs = list(expand.grid(
      bact_genus = bact_genus,
      champi_genus = champi_list$champi_genus[champi_list$Sample == unique(Sample)],
      stringsAsFactors = FALSE
    )),
    .groups = "drop"
  ) %>%
  unnest(pairs)

cooc_bact_champi_count <- cooc_pairs %>%
  group_by(bact_genus, champi_genus) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(desc(n))

write.xlsx(cooc_bact_champi_count,"C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/assos/table/bact_champi.xlsx")

#bact_nema
cooc_pairs_nema <- bact_list %>%
  group_by(Sample) %>%
  summarise(
    pairs = list(expand.grid(
      bact_genus = bact_genus,
      nema_genus = nema_list$nema_genus[nema_list$Sample == unique(Sample)],
      stringsAsFactors = FALSE
    )),
    .groups = "drop"
  ) %>%
  unnest(pairs)

cooc_bact_nema_count <- cooc_pairs_nema %>%
  group_by(bact_genus, nema_genus) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(desc(n))

write.xlsx(cooc_bact_nema_count,"C:/Users/User/OneDrive - Haute Ecole en Hainaut/TFE/2026/assos/table/bact_nema.xlsx")
