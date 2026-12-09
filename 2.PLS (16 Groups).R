suppressPackageStartupMessages({
  library(mixOmics)
  library(tidyverse)
})

## Build PLS objects
X <- t(vst_mat)
stopifnot(nrow(X) == 72)
rownames(X) <- sprintf("S%02d", 1:72)

Group16 <- factor(c(
  rep("FAPDsa_1D", 4),
  rep("FAPDrs_1D", 4),
  rep("FAWDsa_1D", 4),
  rep("FAWDrs_1D", 4),
  rep("WSPDsa_1D", 5),
  rep("WSPDrs_1D", 5),
  rep("WSWDsa_1D", 5),
  rep("WSWDrs_1D", 5),
  
  rep("FAPDsa_28D", 4),
  rep("FAPDrs_28D", 4),
  rep("FAWDsa_28D", 4),
  rep("FAWDrs_28D", 4),
  rep("WSPDsa_28D", 5),
  rep("WSPDrs_28D", 5),
  rep("WSWDsa_28D", 5),
  rep("WSWDrs_28D", 5)
))

stopifnot(length(Group16) == 72)

## Keep top variable genes
N <- 5000
vars <- apply(X, 2, var)
keep <- order(vars, decreasing = TRUE)[seq_len(min(N, length(vars)))]
Xf <- X[, keep]

## Fit PLS-DA
plsda_res <- plsda(
  Xf,
  Group16,
  ncomp = 2
)

scores <- plsda_res$variates$X[, 1:2]

score_df <- data.frame(
  Sample = rownames(scores),
  Comp1  = scores[, 1],
  Comp2  = scores[, 2],
  Group  = Group16
)

score_df <- score_df %>%
  group_by(Group) %>%
  mutate(
    dist = sqrt((Comp1 - mean(Comp1))^2 + (Comp2 - mean(Comp2))^2)
  ) %>%
  ungroup()

## define outliers
cutoff <- quantile(score_df$dist, 0.95)
outliers <- score_df %>% filter(dist > cutoff)

## PLOT
ggplot(score_df, aes(Comp1, Comp2, color = Group)) +
  geom_point(size = 3, alpha = 0.85) +
  geom_text(
    data = outliers,
    aes(label = as.integer(gsub("S", "", Sample))),
    color = "black",
    size = 3,
    fontface= "bold",
    vjust= 0.5, hjust= 0.5,
    show.legend = FALSE
  ) +
  labs(
    title = "PLS-DA (16 Groups)",
    x = "PLS Component 1",
    y = "PLS Component 2"
  ) +
  theme_classic() +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5)
  )
