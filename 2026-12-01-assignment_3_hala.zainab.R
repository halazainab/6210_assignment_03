##***************************
## Assignment 3:
##
## Group 8
##
## 2026-12-01
##
##***************************

rm(list = ls())

### Packages used -------
library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())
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

### Ananlysis Parameters
k = 4
min_length = 100  # Reduces noise from very short fragments
min_hits = 20   # Avoids constructing profiles from sparse annotations
max_ambiguous = 0.05 # Limits the effect of uncertain sequence info

## 2. Function: independently verify sequence coordinates and orientation ----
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

View(df_all)

## 3. Choose one shared TE group using coverage ----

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

# LTR/Gypsy present in all 12 taxa, 
## every taxon has at least 78 fragments that passed quality control

# Select LTR/Gypsy for sequence composition analysis
chosen = "LTR/Gypsy"

df_selected = df_clean |>
  dplyr::filter(family == chosen)

# Inspect the number of fragments per taxon
df_selected |>
  count(taxon, lineage)

## 4. Function: relative 4-mer frequencies ----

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

#3 removing categorical columns as PCA requires numerical inout
mat_profiles = df_profiles |>
  select(-taxon, -lineage) |>
  as.matrix()

# assign row names as labels instead of another variable
rownames(mat_profiles) = df_profiles$taxon

#there are exactly 12 taxa.
dim(mat_profiles)
#the relative frequencies for each taxon sum to approximately 1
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

## 5. PCA ----
pca = prcomp(
  mat_hel, center = TRUE, scale. = FALSE)
# scale = FALSE: don't scale to unit variance because extremely rare k-mers could otherwise receive disproportionately large influence

# calculates the percentage of variation explained by each principal component.
variance = 100 * pca$sdev^2 / sum(pca$sdev^2)

df_pca = bind_cols(
  as_tibble(meta), as_tibble(pca$x[, 1:2]))

#check
dim(df_pca)

scales::show_col(fish(5, option = "Epinephelus_fasciatus"))

p1 = ggplot(
  df_pca, aes(PC1, PC2, colour = lineage)) +
  geom_point(aes(shape = lineage), size = 4) +
  geom_text(aes(label = taxon),
            colour = "black", vjust = -1, size = 3.5) +
  scale_color_fish(
    option = "Epinephelus_fasciatus",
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



## 6. Statistical analysis using PERMANOVA ----

#calculate pairwise distances
d = dist(mat_hel)
View(as.matrix(d))


# Test differences in sequence composition
set.seed(42)

fit = adonis2(d ~ lineage, data = meta, permutations = 9999)

fit

## Does the nucleotide sequence composition of LTR/Gypsy retrotransposons differ between encapsulated and non-encapsulated Trichinella taxa?
## So far... results say YES

#examine dispersion because PERMANOVA can be sensitive to differences in within-group variability, especially with unequal sample sizes

###### Within-group dispersion ----

# Calculate distances to each group's spatial median
bd = betadisper(d, meta$lineage, bias.adjust = TRUE)

# Add distances to taxon metadata
df_disp = meta |>
  mutate(distance = bd$distances)

#### Figure 2- Plot within-group dispersion ----
p2 = ggplot(
  df_disp, aes(lineage, distance, colour = lineage)) +
  geom_jitter(width = 0.08, height = 0, size = 4) +
  stat_summary(fun = mean, geom = "point",
               shape = 18, size = 5, colour = "black") +
  scale_color_fish(option = "Epinephelus_fasciatus",
                   discrete = TRUE, begin = 0.3, end = 1) +
  labs(
    x = NULL,
    y = "Distance to group spatial median",
    title = "Within-group dispersion of LTR/Gypsy composition"
  ) +
  theme_bw() +
  theme(legend.position = "none")

p2

## result: non-encapsulated taxa exhibit greater average within-group compositional dispersion than encapsulated taxa.

ggsave("../output/figure2_dispersion.png", p2,
       width = 7, height = 5, dpi = 300)

## 7. K-mer composition differences----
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

View(df_diff)

# Select the 12 k-mers with the largest differences
top = head(df_diff$kmer, 12)

##### Figure 3 ----
p3 = df_long |>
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
    option = "Epinephelus_fasciatus",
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

p3

ggsave('output/figure3_kmers.png', p3, width = 10, height = 5, dpi = 300)


## result: Non-encapsulated taxa show more AT-rich k-mers among the selected features
## Encapsulated taxa show more GC-rich k-mers among the selected features

# suggests that differences in AT/GC composition may contribute to the separation observed in PCA

## 8. GC Content ----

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

##### Figure 4 - Visualize GC content ----
p4 = ggplot(
  df_gc, aes(lineage, GC, colour = lineage)) +
  geom_jitter(width = 0.08, height = 0, size = 4) +
  stat_summary(fun = mean, geom = "point",
               shape = 18, size = 5, colour = "black") +
  scale_color_fish(
    option = "Epinephelus_fasciatus",
    discrete = TRUE, begin = 0.3, end = 1
  ) +
  scale_y_continuous(labels = scales::label_percent()) +
  labs(
    x = NULL,
    y = "Mean GC content",
    title = "GC content of LTR/Gypsy sequences"
  ) +
  theme_bw()

p4

ggsave("../output/figure4_GC.png", p4,
       width = 7, height = 5, dpi = 300)

## Could GC content explain our PCA separation?
df_pca_gc = df_pca |>
  left_join(df_gc, by = c("taxon", "lineage"))

## correlation between PC1 and GC content
cor(df_pca_gc$PC1, df_pca_gc$GC)

##Result: as GC content increases, PC1 scores decrease in your dataset.


## Final conclusion:
#The PCA showed clear separation between encapsulated and non-encapsulated Trichinella taxa, with PC1 and PC2 explaining 57.8% of the variation in LTR/Gypsy 4-mer composition (Figure 1). 
#PERMANOVA showed that encapsulation status accounted for 36.85% of the variation (p = 0.0048), although non-encapsulated taxa also showed greater within-group dispersion (Figure 2). 
#Among the 12 k-mers with the largest differences, AT-rich sequences were more frequent in non-encapsulated taxa, while GC-rich sequences were more frequent in encapsulated taxa (Figure 3). 
#This pattern was also observed in overall LTR/Gypsy GC content, which was higher in encapsulated taxa (Figure 4). 
#GC content was strongly correlated with PC1 (r = −0.985), suggesting that GC content may be a major contributor to the observed separation. 
#However, these differences may also reflect the shared evolutionary history of the two groups rather than encapsulation itself.
