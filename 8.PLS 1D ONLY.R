suppressPackageStartupMessages({
  library(mixOmics)
  library(tidyverse)
})

keep_idx <- 1:36

X_all <- t(vst_mat)                     
rownames(X_all) <- sprintf("S%02d", 1:72)

X <- X_all[keep_idx, , drop = FALSE]

N <- 5000
vars <- apply(X, 2, var)
keep_genes <- order(vars, decreasing = TRUE)[seq_len(min(N, length(vars)))]
Xf <- X[, keep_genes, drop = FALSE]

Group8 <- factor(c(
  rep("FAPDsa_1D", 4),   # 1–4
  rep("FAPDrs_1D", 4),   # 5–8
  rep("FAWDsa_1D", 4),   # 9–12
  rep("FAWDrs_1D", 4),   # 13–16
  rep("WSPDsa_1D", 5),   # 17–21
  rep("WSPDrs_1D", 5),   # 22–26
  rep("WSWDsa_1D", 5),   # 27–31
  rep("WSWDrs_1D", 5)    # 32–36
))

stopifnot(nrow(Xf) == length(Group8))

plsda_res <- plsda(Xf, Group8, ncomp = 2)

scores <- plsda_res$variates$X[, 1:2]

score_df <- data.frame(
  Sample    = rownames(scores),
  SampleNum = as.integer(sub("^S", "", rownames(scores))),
  Comp1     = scores[, 1],
  Comp2     = scores[, 2],
  Group     = Group8
)

score_df <- score_df %>%
  group_by(Group) %>%
  mutate(
    dist = sqrt((Comp1 - mean(Comp1))^2 + (Comp2 - mean(Comp2))^2)
  ) %>%
  ungroup()

cutoff_q <- 0.95   
cutoff <- quantile(score_df$dist, cutoff_q)
outliers <- score_df %>% filter(dist > cutoff)

ggplot(score_df, aes(Comp1, Comp2, color = Group)) +
  geom_point(size = 6, alpha = 0.85) +
  geom_text(
    data = outliers,
    aes(label = SampleNum),
    color = "black",
    size = 3.9,
    fontface = "bold",
    vjust = 0.5, hjust = 0.5,
    show.legend = FALSE
  ) +
  labs(
    title = paste0("PLS-DA (1D ONLY)"),
    x = "PLS Component 1",
    y = "PLS Component 2"
  ) +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5))
