suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
})

## Read raw counts
counts <- read.csv("Raw_counts(in).csv",
                   header = TRUE,
                   row.names = 1,
                   check.names = FALSE)

counts <- as.matrix(counts)
storage.mode(counts) <- "integer"

# check
dim(counts)  
stopifnot(ncol(counts) == 72)

## metadata with index groups
make_group <- function(idx, condition, diet, treatment, time) {
  tibble(
    SampleID  = sprintf("S%02d", idx),
    Condition = condition,   # FA vs WS
    Diet      = diet,        # PD vs WD
    Treatment = treatment,   # sa vs rs
    Time      = time
  )
}

colData <- bind_rows(
  make_group( 1:4,  "FA","PD","sa","1D"),
  make_group( 5:8,  "FA","PD","rs","1D"),
  make_group( 9:12, "FA","WD","sa","1D"),
  make_group(13:16, "FA","WD","rs","1D"),
  make_group(17:21, "WS","PD","sa","1D"),
  make_group(22:26, "WS","PD","rs","1D"),
  make_group(27:31, "WS","WD","sa","1D"),
  make_group(32:36, "WS","WD","rs","1D"),
  
  make_group(37:40, "FA","PD","sa","28D"),
  make_group(41:44, "FA","PD","rs","28D"),
  make_group(45:48, "FA","WD","sa","28D"),
  make_group(49:52, "FA","WD","rs","28D"),
  make_group(53:57, "WS","PD","sa","28D"),
  make_group(58:62, "WS","PD","rs","28D"),
  make_group(63:67, "WS","WD","sa","28D"),
  make_group(68:72, "WS","WD","rs","28D")
) %>%
  mutate(
    Condition = factor(Condition, levels = c("FA","WS")),
    Diet      = factor(Diet,      levels = c("PD","WD")),
    Treatment = factor(Treatment, levels = c("sa","rs")),
    Time      = factor(Time,      levels = c("1D","28D"))
  )

## Match colData to sample ID
colData <- as.data.frame(colData)
rownames(colData) <- colData$SampleID

colnames(counts) <- sprintf("S%02d", 1:72)
stopifnot(all(colnames(counts) == rownames(colData)))

## Create DESeq2 object & filter low-count genes
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = colData,
  design    = ~ Condition + Diet + Treatment + Time
)

dds <- dds[rowSums(counts(dds)) >= 10, ]

## Normalize size factors & VST transform
dds <- estimateSizeFactors(dds)

norm_counts <- counts(dds, normalized = TRUE)   # normalized counts
vsd <- vst(dds, blind = FALSE)
vst_mat <- assay(vsd)   

## save outputs
write.csv(norm_counts, "DESeq2_normalized_counts.csv")

# Check
dim(norm_counts)
dim(vst_mat)
