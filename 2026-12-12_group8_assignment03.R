##***************************
## Assignment 3 - Group 8
##
## Hala Zainab, Caleb Sloot, James Kania, Kimia Mehrafshan
##
## 2026-12-12
##
##***************************

rm(list = ls())

### Packages used -------
library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter(), base::intersect())
library(viridis)
library(Biostrings)
library(vegan)
#install.packages("fishualize")
library(fishualize)

### Research Question: Does the nucleotide sequence composition of LTR/Gypsy retrotransposons differ between encapsulated and non-encapsulated Trichinella taxa? ----

## 1. Settings and input ----
dir.create('../output', showWarnings = FALSE)
df_manifest = read_csv('../data/manifest.csv', show_col_types = FALSE)

#colour palette
palette = "Epinephelus_fasciatus"

### check if data files are in the correct place
stopifnot(nrow(df_manifest) == 12,
          !anyDuplicated(df_manifest$taxon),
          !anyNA(df_manifest),
          all(file.exists(df_manifest$csv)),
          all(file.exists(df_manifest$fasta)),
          sum(df_manifest$lineage == 'Encapsulated') == 9,
          sum(df_manifest$lineage == 'Non-encapsulated') == 3)

### Analysis Parameters
k = 4
min_length = 100  # Reduces noise from very short fragments
min_hits = 20   # Avoids constructing profiles from sparse annotations
max_ambiguous = 0.05 # Limits the effect of uncertain sequence info

## 2. Function: independently verify sequence coordinates and orientation (Hala) ----
read_taxon = function(taxon, lineage, csv, fasta) {
  df = read_csv(csv, show_col_types = FALSE)
  fa = readDNAStringSet(fasta)
  names(fa) = word(names(fa), 1)
  idx = match(df$qry_id, names(fa))
  stopifnot(!anyDuplicated(names(fa)), !anyNA(idx),
            all(df$qry_start >= 1),
            all(df$qry_end >= df$qry_start),
            all(df$qry_end <= width(fa)[idx]),
            all(df$qry_width == df$qry_end - df$qry_start + 1),
            all(df$matching_repeat %in% c('+', 'C')))
  seqs = subseq(fa[idx], start = df$qry_start, end = df$qry_end)
  rev = df$matching_repeat == 'C'
  if (any(rev)) seqs[rev] = reverseComplement(seqs[rev])
  stopifnot(all(as.character(seqs) == toupper(df$nucl_seq)))
  message(taxon, ': verified ', nrow(df), ' annotations')
  df |> transmute(taxon = .env$taxon, lineage = .env$lineage,
                  family = matching_class, repeat_name = repeat_id,
                  length = qry_width, sequence = as.character(seqs))
}

# pmap runs the same function once for each row in manifest.
# _dfr in pmap_dfr() means that the resulting data frames are combined by rows.
df_all = pmap_dfr(df_manifest |> select(taxon, lineage, csv, fasta), read_taxon)

## 3. Identify TE classes shared by all taxa (James) ----

# makes a list which stores the data for each taxon
ls_csv = split(df_all, ~ taxon)

# a function that can pull the unique matching classes from the data of a single taxon
fn_unique = function(df) {
  unique_class = unique(df$family)
  return(unique_class)
}

# applies the above function to every taxon and saves the output
map_unique_classes = map(ls_csv, fn_unique)

matching_class_common = map_unique_classes[[1]]

# identifies the matching classes in common between all taxa
for(i in 2:length(ls_csv)){
  matching_class_common = intersect(matching_class_common, map_unique_classes[[i]])
}

matching_class_common

## 4. Choose one shared TE group using coverage (Hala) ----

# filter class and calculate the proportion of ambiguous nucleotides
df_te = df_all |>
  filter(
    str_detect(
      family,
      '^(DNA|LTR|LINE|SINE|PLE|RC)/')) |>
  mutate(
    ambiguous = str_count(sequence, '[^ACGT]') / length,
    keep = length >= min_length
    & ambiguous <= max_ambiguous)

df_clean = df_te |> dplyr::filter(keep)

df_candidates = df_clean |> count(family, taxon) |>
  group_by(family) |>
  summarise(
    taxa = n(),
    minimum_hits = min(n),
    .groups = 'drop') |>
  dplyr::filter(
    taxa == nrow(df_manifest),
    minimum_hits >= min_hits) |>
  arrange(desc(minimum_hits), family)

df_candidates

# LTR/Gypsy present in all taxa,
## every taxon has at least 78 fragments that passed quality control

# Select LTR/Gypsy for sequence composition analysis
chosen = "LTR/Gypsy"

df_selected = df_clean |>
  dplyr::filter(family == chosen)

# Inspect the number of fragments per taxon
df_selected |>
  count(taxon, lineage)

## 5. Function: relative 4-mer frequencies (Hala) ----

fn_kmer = function(sequences, k) {
  counts = oligonucleotideFrequency(
    DNAStringSet(sequences), width = k)
  counts / rowSums(counts)
}

# test 4mer function: AAAAC (0.5) contains AAAA and AAAC(0.5) once each
test = fn_kmer('AAAAC', 4)
test

rm(test)

# calculate frequencies for all selected fragments
# each row represents one annotated TE fragment and the 256 frequencies sum to 1.
mat_hits = fn_kmer(df_selected$sequence, k)

# equal weight per fragment within each taxon; equal weight per taxon in PCA/test.
# average the normalized fragment profiles within each taxon.
# Each taxon contributes equally to the PCA and statistical test, regardless of how many TE fragments it contains.
# describes the composition of the annotated TE fragment in each taxon, not the total genomic abundance of the TE

df_profiles = bind_cols(
  df_selected |> select(taxon, lineage),
  as_tibble(mat_hits)
  ) |>
  group_by(taxon, lineage) |>
  summarise(
    across(all_of(colnames(mat_hits)), mean),
    .groups = 'drop') |>
  arrange(taxon)

# removing categorical columns as PCA requires numerical input
mat_profiles = df_profiles |>
  select(-taxon, -lineage) |>
  as.matrix()

# assign row names as labels instead of another variable
rownames(mat_profiles) = df_profiles$taxon

# there is one row per taxon
dim(mat_profiles)
# the relative frequencies for each taxon sum to approximately 1
rowSums(mat_profiles)

# Hellinger transformation: Euclidean distances on square-root frequencies.
# takes the square root of relative frequencies
# to reduce the dominance of abundant k-mers
mat_hel = sqrt(mat_profiles)

meta = df_profiles |>
  select(taxon, lineage) |>
  mutate(lineage = factor(lineage)) |>
  as.data.frame()

rownames(meta) = meta$taxon

#check
identical(rownames(mat_hel), rownames(meta))

## 6. PCA (Hala) ----
pca = prcomp(
  mat_hel, center = TRUE, scale. = FALSE)
# scale = FALSE: don't scale to unit variance because extremely rare k-mers could otherwise receive disproportionately large influence

# calculates the percentage of variation explained by each principal component.
variance = 100 * pca$sdev^2 / sum(pca$sdev^2)

df_pca = bind_cols(
  as_tibble(meta), as_tibble(pca$x[, 1:2]))

#check
dim(df_pca)

p1 = ggplot(
  df_pca, aes(PC1, PC2, colour = lineage)) +
  geom_point(aes(shape = lineage), size = 4) +
  geom_text(aes(label = taxon),
            colour = "black", vjust = -1, size = 3.5) +
  scale_color_fish(
    option = palette,
    discrete = TRUE,
    begin = 0.3,
    end = 1
  ) +
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  scale_y_continuous(expand = expansion(mult = 0.15)) +
  labs(title = paste("TE composition:", chosen),
       x = paste0("PC1 (", round(variance[1], 1), "%)"),
       y = paste0("PC2 (", round(variance[2], 1), "%)"),
       colour = "Encapsulation status",
       shape = "Encapsulation status"
  ) +
  theme_bw()

###### Figure 1 ----
p1

#Save PCA figure
ggsave("../output/figure1_pca.png", p1,
       width = 9, height = 6, dpi = 300)

## 7. Statistical analysis using PERMANOVA (Hala) ----

#calculate pairwise distances
d = dist(mat_hel)

# Test differences in sequence composition
set.seed(42)

fit = adonis2(d ~ lineage, data = meta, permutations = 9999)

fit

#examine dispersion because PERMANOVA can be sensitive to differences in within-group variability, especially with unequal sample sizes

# Calculate distances to each group's spatial median
bd = betadisper(d, meta$lineage, bias.adjust = TRUE)

bd

## 8. K-mer composition differences (Hala) ----
# which specific 4-mers show the largest differences between the groups.
df_long = df_profiles |>
  pivot_longer(
    -c(taxon, lineage),
    names_to = "kmer",
    values_to = "frequency"
  )

#calculate the average frequency of each k-mer per group
df_diff = df_long |>
  group_by(lineage, kmer) |>
  summarise(mean_freq = mean(frequency), .groups = 'drop') |>
  pivot_wider(
    names_from = lineage,
    values_from = mean_freq) |>
  mutate(difference = Encapsulated - `Non-encapsulated`) |>
  arrange(desc(abs(difference)), kmer)

df_diff

# Select the 12 k-mers with the largest differences
top = head(df_diff$kmer, 12)

##### Figure 2 ----
p2 = df_long |>
  dplyr::filter(kmer %in% top) |>
  mutate(kmer = factor(kmer, levels = top)) |>
  ggplot(aes(kmer, frequency, colour = lineage)) +
  geom_point(position = position_jitterdodge(
    jitter.width = 0.12,
    dodge.width = 0.65,
    seed = 42), size = 2) +
  stat_summary(
    fun = mean,
    geom = 'point',
    shape = 18,
    size = 3,
    position = position_dodge(width = 0.65)) +
  scale_color_fish(
    option = palette,
    discrete = TRUE, begin = 0.3, end = 1
  ) +
  scale_y_continuous(
    labels = scales::label_percent(
  )) +
  labs(
    x = '4-mer',
    y = 'Mean fragment frequency per taxon',
    title = '12 largest descriptive group differences') +
  theme_bw()

p2

ggsave('../output/figure2_kmers.png', p2, width = 10, height = 5, dpi = 300)

## 9. GC Content (Hala) ----

# Calculate GC content for each LTR/Gypsy fragment:
  # calculates the GC proportion of each fragment and then averages it per taxon, maintaining the same equal-fragment weighting approach used in k-mer analysis

df_gc = df_selected |>
  mutate(
    GC = letterFrequency(
      DNAStringSet(sequence),
      letters = "GC",
      as.prob = TRUE
    )[, 1]
  ) |>
  group_by(taxon, lineage) |>
  summarise(GC = mean(GC), .groups = "drop")

##### Figure 3 - Visualize GC content ----
p3 = ggplot(
  df_gc, aes(lineage, GC, colour = lineage)) +
  geom_jitter(width = 0.08, height = 0, size = 4) +
  stat_summary(fun = mean, geom = "point",
               shape = 18, size = 5, colour = "black") +
  scale_color_fish(
    option = palette,
    discrete = TRUE, begin = 0.3, end = 1
  ) +
  scale_y_continuous(labels = scales::label_percent()) +
  labs(
    x = NULL,
    y = "Mean GC content",
    title = "GC content of LTR/Gypsy sequences"
  ) +
  theme_bw()

p3

ggsave("../output/figure3_GC.png", p3,
       width = 7, height = 5, dpi = 300)

## Could GC content explain our PCA separation?
df_pca_gc = df_pca |>
  left_join(df_gc, by = c("taxon", "lineage"))

## correlation between PC1 and GC content
cor(df_pca_gc$PC1, df_pca_gc$GC)

## 10. PCA for every shared TE family (Caleb) ----

# shared TE families from section 4
df_shared = df_clean |>
  dplyr::filter(family %in% df_candidates$family)

# calculate 4-mer frequencies for every fragment
mat_oligo = fn_kmer(df_shared$sequence, k)

# combine te annotations with 4-mer frequencies
df_shared_kmer = df_shared |>
  bind_cols(as_tibble(mat_oligo))

# calculate average 4-mer frequencies per taxon and te
df_shared_mean = df_shared_kmer |>
  group_by(taxon, lineage, family) |>
  summarise(across(all_of(colnames(mat_oligo)), mean)) |>
  ungroup()

# split data into separate dfs by te families
te_data = df_shared_mean |>
  ungroup() |>
  split(~ family)

# select 4-mer frequency columns from each df
te_kmers = map(te_data, select, all_of(colnames(mat_oligo)))

# perform pca
te_pca = map(te_kmers, prcomp, center = TRUE, scale. = FALSE)

# extract pca scores
te_scores = map(te_pca, "x")

# convert each matrix into a df
te_scores = map(te_scores, as.data.frame)

# keep info on taxon, lineage, and te families
te_info = map(te_data, select, taxon, lineage, family)
te_pca_results = map2(te_info, te_scores, bind_cols)
df_te_pca = bind_rows(te_pca_results)

##### Figure 4 ----
p4 = df_te_pca |>
  ggplot(aes(x = PC1, y = PC2, colour = lineage)) +
  geom_point(size = 3) +
  facet_wrap(~ family, scales = "free", ncol = 3) +
  scale_color_fish(
    option = palette,
    discrete = TRUE, begin = 0.3, end = 1
  ) +
  labs(title = "PCA of 4-mer Composition Across Shared TE Classifications",
       x = "Principal Component 1",
       y = "Principal Component 2",
       colour = "Encapsulation status") +
  theme_bw()

p4

# save PCA plot
ggsave("../output/figure4_all_families_pca.png", p4, width = 12, height = 6)
