## Non-zero gene counts per sample

# Raw counts
nonzero_raw <- colSums(counts > 0)

# Normalized counts
nonzero_norm <- colSums(norm_counts > 0)

# Combine into dataframe
nonzero_df <- data.frame(
  Sample = names(nonzero_raw),
  Raw = nonzero_raw,
  Normalized = nonzero_norm
)

head(nonzero_df)

library(ggplot2)

# Melt for ggplot
nonzero_long <- nonzero_df %>%
  pivot_longer(cols = c(Raw, Normalized),
               names_to = "Type",
               values_to = "NonZeroGenes")

ggplot(nonzero_long, aes(x = Sample, y = NonZeroGenes, fill = Type)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_bw() +
  theme(axis.text.x = element_blank()) +  # too many samples
  labs(title = "Non-zero Gene Counts per Sample",
       y = "Number of Genes with Expression > 0")

ggplot(nonzero_long, aes(x = Type, y = NonZeroGenes, fill = Type)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.5) +
  theme_bw() +
  labs(title = "Non-zero Gene Counts (QC Check)",
       y = "Genes with counts > 0")
