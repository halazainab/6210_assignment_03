##***************************
## Assignment 3 - Group 8
##
## Caleb Sloot
##
## 2026-11-26
##
##***************************

rm(list = ls())

#import libraries
library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())
library(Biostrings)
library(viridis)

#import dataframes
df_genotypes <- read_csv("../data/2026-10-19_trich_genotypes.csv")
csv_files <- list.files("../data/", pattern = "^GCA_.*\\.csv$", full.names = TRUE)

#create a data frame with all trich species
trich_combined_df <- read_csv(csv_files, id = "accession")

#inspect the df
class(trich_combined_df)
names(trich_combined_df)
head(trich_combined_df)
unique(trich_combined_df$accession)

#clean accession column to show only accession #
trich_combined_df <- trich_combined_df |>
  mutate(accession = basename(accession),
  accession = str_remove(accession, ".csv$"))

#assign species name based on accession number and move it beside accession number
trich_combined_df <- trich_combined_df |>
  mutate(species = df_genotypes$Taxon[match(accession, df_genotypes$Assembly_Accession)]) |>
  relocate(species, .after = accession)
unique(trich_combined_df$species)

#copilot gave these 3 of our 12 trich species as non-encapsulated
non_encapsulated <- c("Trichinella pseudospiralis", "Trichinella papuae", "Trichinella zimbabwensis")

#create encapsulation column in df
trich_combined_df <- trich_combined_df |>
  mutate(encapsulation = if_else(
  species %in% non_encapsulated, "Non-encapsulated", "Encapsulated")) |>
  relocate(encapsulation, .after = species)
unique(trich_combined_df$matching_class)
unique(trich_combined_df$matching_repeat)
non_te <- c("Simple_repeat", "Low_complexity", "Unknown",
  "Satellite", "snRNA", "rRNA", "ARTEFACT")

#remove non-tes from df
trich_combined_df <- trich_combined_df |>
  filter(matching_class %notin% non_te)

#identify number of species containing each matching_class
te_families <- trich_combined_df |>
  group_by(matching_class) |>
  summarise(num_species = n_distinct(species)) |>
  arrange(desc(num_species))

#find shared te across all 12 species
shared_families <- te_families |>
  filter(num_species == 12)

#count and keep te families with at least 20 hits per species
te_counts <- trich_combined_df |>
  count(matching_class, species, name = "num_hits") |>
  filter(num_hits >= 20)

#find shared te families with at least 20 hits
shared_families_20 <- te_counts |>
  group_by(matching_class) |>
  summarise(num_species = n_distinct(species)) |>
  filter(num_species == 12)

#keep shared te families with at least 20 hits per species
trich_filtered_df <- trich_combined_df |>
  filter(matching_class %in% shared_families_20$matching_class)

#count annotated hits for each shared matching_class
trich_filtered_df |>
  count(matching_class) |>
  arrange(desc(n))

#inspect nucleotide sequences
head(trich_filtered_df$nucl_seq)
sum(is.na(trich_filtered_df$nucl_seq))
summary(trich_filtered_df$nucl_seq)

#convert nucleotide sequences to DNAStringSet
dna_sequences <- DNAStringSet(trich_filtered_df$nucl_seq)
df_oligo <- oligonucleotideFrequency(dna_sequences,
  width = 4, as.prob = TRUE)

#combine te annotations with 4-mer frequencies
trich_kmer_df <- trich_filtered_df |>
  bind_cols(as_tibble(df_oligo))

#convert DNAStringSet back to character strings
trich_kmer_df$nucl_seq <- as.character(trich_kmer_df$nucl_seq)

#calculate average 4-mer frequencies per species and te
trich_kmer_mean <- trich_kmer_df |>
  group_by(species, encapsulation, matching_class) |>
  summarise(across(all_of(colnames(df_oligo)), mean)) |>
  ungroup()

#performing pca for one te family to start (LTR/Gypsy)

#retrieve only LTR/Gypsy
gypsy_df <- trich_kmer_mean |>
  filter(matching_class == "LTR/Gypsy")

#select all 4-mers
gypsy_kmers <- gypsy_df |>
  select(all_of(colnames(df_oligo)))

#perform pca on the te family
gypsy_pca <- prcomp(gypsy_kmers, center = TRUE, scale. = FALSE)
summary(gypsy_pca)

#create df for plotting
gypsy_pca_df <- as.data.frame(gypsy_pca$x)
gypsy_pca_df <- gypsy_pca_df |>
  mutate(species = gypsy_df$species,
  encapsulation = gypsy_df$encapsulation)

#visualize the results through ggplot
gypsy_pca_df |>
  ggplot(aes(x = PC1, y = PC2, colour = encapsulation)) +
  geom_point(size = 4) +
  labs(title = "PCA of LTR/Gypsy 4-mer Composition",
  x = "PC1",
  y = "PC2",
  colour = "Encapsulation Status")
summary(gypsy_pca)

#split data into seperate dfs by te families
te_data <- trich_kmer_mean |>
  ungroup() |>
  split(~ matching_class)

#select 4-mer frequency columns from each df
te_kmers <- map(te_data, select, all_of(colnames(df_oligo)))

#perform pca
te_pca <- map(te_kmers, prcomp, center = TRUE, scale. = FALSE)

#extract pca scores
te_scores <- map(te_pca, "x")

#convert each matrix into a df
te_scores <- map(te_scores, as.data.frame)

#keep info on species, encapsulation, and te families
te_info <- map(te_data, select, species, encapsulation, matching_class)
te_pca_results <- map2(te_info, te_scores, bind_cols)
trich_pca_df <- bind_rows(te_pca_results)

#plot pca results
trich_pca_df |>
  ggplot(aes(x = PC1, y = PC2, colour = encapsulation)) +
  geom_point(size = 3) +
  facet_wrap(~ matching_class, scales = "free", ncol = 3) +
  labs(title = "PCA of 4-mer Composition Across Shared TE Classifications",
  x = "Principal Component 1",
  y = "Principal Component 2",
  colour = "Encapsulation Status")

#save PCA plot
ggsave("../output/trichinella_pca.png", width = 12, height = 6)
