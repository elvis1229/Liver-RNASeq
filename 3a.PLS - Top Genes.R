## ====== COMPONENT 1 ========== ##
# ===================================
comp1_scores <- plsda_res$variates$X[, 1]

# Make sure ordering matches Xf rows
stopifnot(all(names(comp1_scores) == rownames(Xf)))

suppressPackageStartupMessages({
  library(tidyverse)
  library(broom)
  library(org.Mm.eg.db)
  library(clusterProfiler)
})

strip_ens_version <- function(x) sub("\\..*$", "", x)

# Prepare data
expr <- Xf                      # samples x genes
genes <- colnames(expr)

results <- map_dfr(genes, function(g) {
  fit <- lm(expr[, g] ~ comp1_scores)
  tid <- tidy(fit)
  
  tibble(
    ENSEMBL = strip_ens_version(g),
    beta   = tid$estimate[2],   # effect size (direction)
    pval   = tid$p.value[2]
  )
})

# Adjust p-values
results <- results %>%
  mutate(padj = p.adjust(pval, method = "BH"))

# Map Ensembl -> SYMBOL
map <- bitr(unique(results$ENSEMBL),
            fromType = "ENSEMBL",
            toType   = "SYMBOL",
            OrgDb    = org.Mm.eg.db)

res_annot <- results %>%
  left_join(map, by = "ENSEMBL") %>%
  filter(!is.na(SYMBOL))

# Pick top N by significance
top_n <- 25
top_genes <- res_annot %>%
  arrange(padj) %>%
  slice_head(n = top_n)

library(ggplot2)

ggplot(top_genes,
       aes(x = reorder(SYMBOL, -log10(padj)),
           y = -log10(padj),
           fill = beta > 0)) +
  geom_col(width = 0.75) +
  coord_flip() +
  scale_fill_manual(
    values = c("TRUE" = "#0072B2", "FALSE" = "red"),
    labels = c(
  "TRUE" = "Positive",
  "FALSE" = "Negative"
),
    name = "Loading Direction"
  ) +
  labs(
    title = "Top Genes of PLS Component 1",
    x = NULL,
    y = expression(-log[10]("adj. p-value"))
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5)
  )

## =========== COMPONENT 2 =========== ##

comp2_scores <- plsda_res$variates$X[, 2]

stopifnot(all(names(comp2_scores) == rownames(Xf)))

suppressPackageStartupMessages({
  library(tidyverse)
  library(broom)
  library(org.Mm.eg.db)
})

strip_ens_version <- function(x) sub("\\..*$", "", x)

expr  <- Xf
genes <- colnames(expr)

results_c2 <- map_dfr(genes, function(g) {
  fit <- lm(expr[, g] ~ comp2_scores)
  tid <- tidy(fit)
  
  tibble(
    ENSEMBL = strip_ens_version(g),
    beta   = tid$estimate[2],   # direction & strength
    pval   = tid$p.value[2]
  )
})

# Multiple testing correction
results_c2 <- results_c2 %>%
  mutate(padj = p.adjust(pval, method = "BH"))

# Map IDs
map <- bitr(unique(results_c2$ENSEMBL),
            fromType = "ENSEMBL",
            toType   = "SYMBOL",
            OrgDb    = org.Mm.eg.db)

res2_annot <- results_c2 %>%
  left_join(map, by = "ENSEMBL") %>%
  filter(!is.na(SYMBOL))

# Select top genes by significance
top_n <- 25
top_genes_c2 <- res2_annot %>%
  arrange(padj) %>%
  slice_head(n = top_n)
library(ggplot2)

ggplot(top_genes_c2,
       aes(x = reorder(SYMBOL, -log10(padj)),
           y = -log10(padj),
           fill = beta > 0)) +
  geom_col(width = 0.75) +
  coord_flip() +
  scale_fill_manual(
    values = c("TRUE" = "#0072B2", "FALSE" = "red"),
    labels = c("Negative", "Positive"),
    name = "Loading Direction"
  ) +
  labs(
    title = "Top Genes of PLS Component 2",
    x = NULL,
    y = expression(-log[10]("adj. p-value"))
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5)
  )

