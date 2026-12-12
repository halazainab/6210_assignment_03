##***************************
## Assignment 3
##
## James Kania
##
## 2026-12-01
##
##***************************

#Does the relative abundance of distinct DNA sequence variants within shared transposable element families differ between encapsulated and non-encapsulated Trichinella lineages?
#Look at the evolution of TE in encapsulated vs non-encapsulated (kmer)

#Clear global environment
rm(list = ls())

## Import libraries----
library(viridis)
theme_set(theme_light())

library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())

library(Biostrings)

## Read in data----
genotypes = read_csv("../data/2026-10-19_trich_genotypes.csv")

csv_names=c("GCA_001447425.1.csv", "GCA_001447455.1.csv", "GCA_001447505.1.csv", "GCA_001447565.2.csv", "GCA_001447575.1.csv", "GCA_001447585.1.csv", "GCA_001447595.1.csv", "GCA_001447655.1.csv", "GCA_001447665.1.csv", "GCA_001447745.1.csv", "GCA_001447755.1.csv")

# use a for loop to download the csv file for each species, using the above list
for(i in csv_names){
  file_path = str_c("../data/", i, sep="")
  file_name = str_c("csv_", i, sep="")
  file_name = str_replace(file_name, ".csv", "")
  assign(file_name, read_csv(file_path))
}

## Identify TE classes of interest----

## Get a list of dna TE classes in common between all species, and from there, just the classes that have at least 20 annotated hits in each species

# makes a list which stores the csv file for each species
ls_csv = list(murrelli = csv_GCA_001447425.1, nelsoni = csv_GCA_001447455.1, spT9 = csv_GCA_001447505.1, nativa = csv_GCA_001447565.2, pseudospiralis = csv_GCA_001447575.1, britovi = csv_GCA_001447585.1, spiralis = csv_GCA_001447595.1, patagoniensis = csv_GCA_001447655.1, zimbabwensis = csv_GCA_001447665.1, spT8 = csv_GCA_001447745.1, papuae = csv_GCA_001447755.1)

# a function that can pull the unique matching classes from a single csv file
fn_unique = function(df) {
  unique_class = unique(df$matching_class)
  return(unique_class)
}

# applies the above function to every csv and saves the output
map_unique_classes = map(ls_csv, fn_unique)

matching_class_common = map_unique_classes[[1]]

# identifies the matching classes in common between all species
for(i in 2:11){
  matching_class_common = intersect(matching_class_common, map_unique_classes[[i]])
}

# takes just the DNA transposable elements from the list of matching classes in common
common_dna_te = c("DNA/TcMar-Tc4", "DNA/TcMar-Tc1", "DNA/MULE-MuDR", "DNA/PIF-Harbinger", "DNA/TcMar-Mariner", "DNA/TcMar-Pogo")

# a function that takes a single csv and retrieves a list of matching classes that are (1) in the common_dna_te list and (2) have at least 20 annotated hits
fn_abundant_te = function(df){
  abundant_te = df |>
    filter(matching_class %in% common_dna_te) |>
    group_by(matching_class) |>
    count() |>
    filter(n > 19) |>
    pull(matching_class)
  
  return(abundant_te)
}

# applies the above function to every csv and saves the output
map_abundant_te = map(ls_csv, fn_abundant_te)

abundant_dna_te_common = map_abundant_te[[1]]

# identifies the abundant (>= 20) DNA transposable elements in common between all species
for(i in 2:11){
  abundant_dna_te_common = intersect(abundant_dna_te_common, map_abundant_te[[i]])
}

abundant_dna_te_common #only DNA/TcMar-Tc1 fits the criteria

##Clean data----

###Merge csv files into one, filter for TE of interest (DNA/TcMar-Tc1), select for columns of interest, and add new columns for species name and whether it is encapsulated or not

spec_names = names(ls_csv)
ls_csv_spec_names = list()
non_encap_sp = list("pseudospiralis", "papuae", "zimbabwensis")

for(i in 1:11){
  
  if(spec_names[i] %in% non_encap_sp){
    encaps = "Not Encapsulated"
  } else {
    encaps = "Encapsulated"
  }
  
  temp_df = ls_csv[[i]] |>
    filter(matching_class == abundant_dna_te_common) |>
    select(matching_class, nucl_seq) |>
    mutate(species = spec_names[i]) |>
    mutate(encapsulation = encaps)
  
  ls_csv_spec_names[[i]] = temp_df
}

df_trich_combined = bind_rows(ls_csv_spec_names)
View(df_trich_combined)

##Plots----

##bar graph comparing the relative abundance DNA/TcMar-Tc1 between encapsulated and non-encapsulated Trichinella species

rel_abund_dna_variants = df_trich_combined |>
  group_by(species, encapsulation) |>
  summarise(count = n()) |>
  ggplot(aes(x = species,
             y = count,
             fill = encapsulation)) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Comparing abundance of DNA/TcMar-Tc1 variants found in encapsulated and non-encapsulated Trichinella species",
    x = "Species",
    y = "Abundance of DNA/TcMar-Tc1 sequence variants",
    fill = "Encapsulation"
  )

ggsave("rel_abund_dna_variants.png", path = "../output")

##boxplots comparing the 3-mer frequencies of DNA/TcMar-Tc1 variants between encapsulated and non-encapsulated species. The the 64 possible 3-mers are shown throughout 3 different figures to improve readability

kmer_freqs_1 = df_trich_combined |>
  bind_cols(oligonucleotideFrequency(DNAStringSet(df_trich_combined$nucl_seq), width = 3, as.prob = TRUE)[,1:22]) |> 
  pivot_longer(AAA:CCC, names_to = "kmer", values_to = "perc") |>
  ggplot(aes(x = kmer, y = perc)) +
  geom_boxplot() +
  facet_grid(encapsulation ~ .) +
  labs(
    title = "Comparing 3-mer frequencies in DNA/TcMar-Tc1 variants found in encapsulated and non-encapsulated Trichinella species",
    x = "3-mer",
    y = "Frequency",
  )

ggsave("kmer_freqs_1.png", path = "../output")

kmer_freqs_2 = df_trich_combined |>
  bind_cols(oligonucleotideFrequency(DNAStringSet(df_trich_combined$nucl_seq), width = 3, as.prob = TRUE)[,23:43]) |>
  pivot_longer(CCG:GGG, names_to = "kmer", values_to = "perc") |>
  ggplot(aes(x = kmer, y = perc)) +
  geom_boxplot() +
  facet_grid(encapsulation ~ .) +
  labs(
    title = "Comparing 3-mer frequencies in DNA/TcMar-Tc1 variants found in encapsulated and non-encapsulated Trichinella species",
    x = "3-mer",
    y = "Frequency",
  )

ggsave("kmer_freqs_2.png", path = "../output")

kmer_freqs_3 = df_trich_combined |>
  bind_cols(oligonucleotideFrequency(DNAStringSet(df_trich_combined$nucl_seq), width = 3, as.prob = TRUE)[,44:64]) |>
  pivot_longer(GGT:TTT, names_to = "kmer", values_to = "perc") |>
  ggplot(aes(x = kmer, y = perc)) +
  geom_boxplot() +
  facet_grid(encapsulation ~ .) +
  labs(
    title = "Comparing 3-mer frequencies in DNA/TcMar-Tc1 variants found in encapsulated and non-encapsulated Trichinella species",
    x = "3-mer",
    y = "Frequency",
  )

ggsave("kmer_freqs_3.png", path = "../output")
