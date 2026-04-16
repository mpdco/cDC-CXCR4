suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(data.table)
})

setwd("~/Bioinformatics/MPC272_Exploration CXCR4 datasets/Kim human DC scRNAseq")

seu <- readRDS("GSE131907_DC_log2TPM_seurat.rds")

# Check basic structure
print(seu)
table(Idents(seu))

# ---- Load annotation file ----
annot <- fread("GSE131907_Lung_Cancer_cell_annotation.txt.gz")

# Combine barcode and sample to match Seurat colnames
annot[, FullBarcode := paste0(Barcode, "_", Sample)]

# Create mapping: FullBarcode → Cell_subtype
barcode_to_subtype <- setNames(annot$Cell_subtype, annot$FullBarcode)

# Add Cell_subtype info to Seurat object
seu$Cell_subtype <- barcode_to_subtype[colnames(seu)]

# Check how many are matched
cat("Cell subtype label success rate:\n")
print(table(seu$Cell_subtype, useNA = "always"))

#### Run this to visualise which cluster corresponds to which cell type
Idents(seu) <- "seurat_clusters"
table(Idents(seu), seu$Cell_subtype)

# ---- Plot tSNE with cluster labels ----
# Set identity to Cell_subtype
Idents(seu) <- "Cell_subtype"

bright_colours <- c(
  "pDCs" = "lightskyblue",           # light blue
  "CD207+CD1a+ LCs" = "lightpink4", # yellow
  "CD1c+ DCs" = "cadetblue4",# lavender
  "CD163+CD14+ DCs" = "darkolivegreen4", # pink/red
  "CD141+ DCs" = "indianred3",  # light green
  "Activated DCs" = "lightsalmon1"    # orange
)

cluster_levels <- levels(Idents(seu))
colors_to_use <- bright_colours[cluster_levels]

# Generate and save tSNE plot
annot_plot <- DimPlot(
  seu, reduction = "tsne",
  group.by = "Cell_subtype",
  repel = TRUE,
  label.size = 4,
  cols = colors_to_use,
  pt.size = 0.8,
  alpha = 0.6
) + 
  theme_void() +
  theme(
    plot.title = element_blank(),
    legend.position = "none"   # <- hides continuous scale bar
  )


annot_plot$layers[[1]]$aes_params$shape <- 16

print(annot_plot)
ggsave("annotated_kim_tsne.png", 
       plot = annot_plot, width = 4, height = 4, dpi = 600,
       bg = "transparent")


# ===== Plot individual genes =====
# Example gene list to test

feature_plot <- FeaturePlot(
  seu, features = "CLEC9A", 
  pt.size = 0.8, alpha = 0.6, 
  min.cutoff = "q10", max.cutoff = "q90"
) + 
  theme_void() +
  theme(
    plot.title = element_blank(),
    legend.position = "none",   # <- hides continuous scale bar
    plot.background = element_rect(fill = NA, colour = NA),   # transparent outer background
    panel.background = element_rect(fill = NA, colour = NA)   # transparent panel background
  )

feature_plot$layers[[1]]$aes_params$shape <- 16
print(feature_plot)
ggsave("CLEC9A_kim_UMAP.png", plot = feature_plot, 
       width = 4, height = 4, dpi = 600,
       bg = "transparent")

# ===== Add human CXCR4 signature score =====
# Read your signature file (one gene per line)
sig_file <- "CXCR4hi_human_ortholog_signature.txt"
signature_genes <- scan(sig_file, what = character())

# Filter for genes present in object
signature_genes <- signature_genes[signature_genes %in% rownames(seu)]
cat("Signature genes present in dataset:", length(signature_genes), "\n")

# Add signature score
seu <- AddModuleScore(
  object = seu,
  features = list(signature_genes),
  name = "CXCR4_Sig"
)

feature_plot <- FeaturePlot(
  seu, features = "CXCR4_Sig1", 
  pt.size = 0.8, alpha = 0.6, 
  min.cutoff = "q10", max.cutoff = "q90"
) + 
  theme_void() +
  theme(
    plot.title = element_blank(),
    legend.position = "none",   # <- hides continuous scale bar
    plot.background = element_rect(fill = NA, colour = NA),   # transparent outer background
    panel.background = element_rect(fill = NA, colour = NA)   # transparent panel background
  )

feature_plot$layers[[1]]$aes_params$shape <- 16
print(feature_plot)
ggsave("CXCR4hiSig_kim_UMAP.png", plot = feature_plot, 
       width = 4, height = 4, dpi = 600,
       bg = "transparent")
