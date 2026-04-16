# Minimal script to generate Bosteels-style triwise radar plot (no FDR, no files, one plot)
# Author: <your name> | 2025-08-10

library(Seurat)
library(DESeq2)
library(triwise)
library(Matrix)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(devtools)
library(ggplotify)

setwd("~/Bioinformatics/MPC272_Exploration CXCR4 datasets/Bosteels_IRE1_scRNAseq")

IN_RDS <- "GSE279232_cDC1_LNP-CpG-pIC8h_triads.rds"  # subsetted Seurat object
TRIAD <- c("eLNPs_8h", "pIC_LNPs_8h", "CpG_LNPs_8h")
GOI <- c("Cxcr4", "Ccr7", "Apol7c", "Fas", "Cd80", "Cd86", "Cd274", "Cd40", "Fscn1")


srt <- readRDS(IN_RDS)
srt <- subset(srt, subset = Condition_v2 %in% TRIAD)
srt$Condition_v2 <- factor(srt$Condition_v2, levels = TRIAD)
counts <- GetAssayData(srt, slot = "counts")
meta   <- srt@meta.data

# Pseudobulk by condition
G <- sparse.model.matrix(~ 0 + Condition_v2, data = meta)
pb_counts <- counts %*% G
colnames(pb_counts) <- levels(srt$Condition_v2)

# VST normalization
col_data <- data.frame(row.names = colnames(pb_counts), condition = colnames(pb_counts))
dds <- DESeqDataSetFromMatrix(countData = pb_counts, colData = col_data, design = ~1)
vst_mat <- varianceStabilizingTransformation(dds, blind = TRUE)
E <- assay(vst_mat)

# Triwise plotting
barycoords <- transformBarycentric(E)
attr(barycoords, "conditions") <- TRIAD  # ensures proper axis labels

p <- plotDotplot(
  barycoords,
  Gdiffexp   = rownames(barycoords),  # show all genes
  Goi        = GOI,                   # highlight genes
  Coi        = TRIAD,
  rmax       = 9,
  showlabels = FALSE,
  colorby    = "diffexp",
  colorvalues = list(
    diffgset = "firebrick1",     # GOIs
    diffall  = "gray60"   # all others
  ),
  sizevalues  = c("FALSE" = 0.1, "TRUE" = 9),
  alphavalues = c("FALSE" = 0.8, "TRUE" = 1),
  baseangle   = 0
) +
  theme(legend.position = "none")
print(p)
gg <- as.ggplot(p)
ggsave("Bosteels_triwise.png", plot = gg, width = 4, height = 4, dpi = 600)


barycoords <- transformBarycentric(E)
attr(barycoords, "conditions") <- TRIAD

p <- plotDotplot(
  barycoords,
  Gdiffexp   = NULL,
  Goi        = NULL,
  Coi        = TRIAD,
  rmax       = 9,
  showlabels = FALSE,
  colorby    = "diffexp",
  baseangle  = 0
)

df <- as.data.frame(barycoords)
df$gene <- rownames(df)
df$highlight <- df$gene %in% GOI  # TRUE for GOIs, FALSE otherwise

library(ggplot2)
library(ggrepel)

# Add points to the plot
p <- p +
  geom_point(data = df,
             aes(x, y, color = highlight),
             size = ifelse(df$highlight, 2, 0.4),
             alpha = 0.8,
             shape = 16,
             inherit.aes = FALSE) +
  scale_color_manual(values = c("FALSE" = "gray60", "TRUE" = "red")) +
  geom_text_repel(data = subset(df, highlight),
                  aes(x, y, label = gene),
                  color = "red", size = 3,
                  box.padding = 0.3, point.padding = 0.2,
                  segment.color = "red") +
  theme(legend.position = "none")

print(p)
