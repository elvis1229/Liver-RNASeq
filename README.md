# Liver-RNASeq
**Project Overview**
This project investigates the effects of wildfire smoke exposure and diet on the mouse liver transcriptome using RNA sequencing (RNA-seq) data. The objective is to characterize molecular responses to environmental pollutant exposure and identify transcriptomic patterns associated with experimental conditions.

**Experimental Design**
The dataset consists of 72 biological samples from C57BL/6 female mice across 16 experimental groups, categorized by:
Exposure: Filtered air (FA) or woodsmoke (WS)
Diet: Purified diet (PD) or Western diet (WD)
Treatment: Saline or resolvin
Time point: 1 or 28 days post-exposure

**Computational Workflow**
Raw RNA-seq count preprocessing and metadata construction
Low-expression gene filtering
DESeq2 size-factor normalization
Variance-stabilizing transformation (VST)
Feature selection based on gene expression variance
Partial least squares discriminant analysis (PLS-DA)
Distance-based outlier identification
Subgroup-specific transcriptomic analysis
Gene-level linear regression and multiple-testing correction
Gene annotation and scientific data visualization

**Technologies and R Packages**
R and RStudio
DESeq2
mixOmics
tidyverse
ggplot2
broom
clusterProfiler
org.Mm.eg.db

