# ---------------------------------------------
# Reproduce UMAP from Bosteels et al.
# Annotated UMAP of splenic cDC1 clusters
# ---------------------------------------------

library(Seurat)
library(ggplot2)

setwd("~/Bioinformatics/MPC272_Exploration CXCR4 datasets/Bosteels cDC1 scRNAseq")

# Load R object
bosteels <- readRDS("GSE228544_seuratObj_paper_dietSAM2and3_WT_subset_2023.rds")
bosteels <- UpdateSeuratObject(bosteels)

# Set identities to cleaned manual annotations
bosteels$annotated_clusters_clean <- bosteels$final_annotation2021
Idents(bosteels) <- bosteels$annotated_clusters_clean

# Ensure UMAP coordinates are accessible
if (!"UMAP_1" %in% colnames(bosteels@meta.data)) {
  umap_coords <- Embeddings(bosteels, "SCT_umap")
  colnames(umap_coords) <- c("UMAP_1", "UMAP_2")
  bosteels <- AddMetaData(bosteels, umap_coords)
}

# Define pastel colors (similar to paper)
pastel_colors <- c(
  "Pre-cDC1s" = "#a6cee3",           # light blue
  "Proliferating cDC1s" = "#ffff99", # yellow
  "Early immature cDC1s" = "#cab2d6",# lavender
  "Late immature cDC1s" = "#fb9a99", # pink/red
  "Early mature cDC1s" = "#b2df8a",  # light green
  "Late mature cDC1s" = "#fdbf6f"    # orange
)

bright_colours <- c(
  "Pre-cDC1s" = "skyblue",           # light blue
  "Proliferating cDC1s" = "lightpink4", # yellow
  "Early immature cDC1s" = "cadetblue4",# lavender
  "Late immature cDC1s" = "darkolivegreen4", # pink/red
  "Early mature cDC1s" = "indianred3",  # light green
  "Late mature cDC1s" = "lightsalmon1"    # orange
)

  
# Match the actual levels to the colors
cluster_levels <- levels(Idents(bosteels))
colors_to_use <- bright_colours[cluster_levels]

# Plot UMAP
annot_plot <- DimPlot(
  object = bosteels,
  reduction = "SCT_umap",
  group.by = "annotated_clusters_clean",
  repel = TRUE,
  label.size = 4,
  cols = colors_to_use,
  pt.size = .4,
  alpha = 0.6
) + 
  theme_void() +
  theme(
    plot.title = element_blank(),
    legend.position = "none"   # <- hides continuous scale bar
  )
  

annot_plot$layers[[1]]$aes_params$shape <- 16

print(annot_plot)
ggsave("annotated_bosteels UMAP.png", 
       plot = annot_plot, width = 4, height = 4, dpi = 600,
       bg = "transparent")


### Generating plots

# Feature plots
feature_plot <- FeaturePlot(
  bosteels, features = "Cxcr4", 
  pt.size = 0.4, alpha = 0.6, 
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
ggsave("Cxcr4_bosteels_UMAP.png", plot = feature_plot, 
       width = 4, height = 4, dpi = 600,
       bg = "transparent")

### Feature plots for CXCR4_hi signature

signature_genes <- readLines("CXCR4hi_top20_signature.txt")
# Filter genes that are actually present in the Seurat object
signature_present <- signature_genes[signature_genes %in% rownames(bosteels)]
cat("Using", length(signature_present), "genes out of", length(signature_genes), "in signature.\n")

#Add signature score to Seurat object
bosteels <- AddModuleScore(bosteels, features = list(signature_present), name = "CXCR4hiSig")

#Plot UMAP with the signature overlaid
sig_plot <- FeaturePlot(
  bosteels, features = "CXCR4hiSig1", 
  pt.size = 0.4, alpha = 0.6, 
  min.cutoff = "q10", max.cutoff = "q90"
) + 
  theme_void() +
  theme(
    plot.title = element_blank(),
    legend.position = "none",   # <- hides continuous scale bar
    plot.background = element_rect(fill = NA, colour = NA),   # transparent outer background
    panel.background = element_rect(fill = NA, colour = NA)   # transparent panel background
  )

sig_plot$layers[[1]]$aes_params$shape <- 16
print(sig_plot)
ggsave("CXCR4_hi_sig_bosteels UMAP.png", plot = sig_plot, 
       width = 4, height = 4, dpi = 600,
       bg = "transparent")


### Generate violin plots
vln_cxcr4 <- VlnPlot(
  bosteels,
  features = "Cxcr4",
  group.by = "annotated_clusters_clean",
  pt.size = 0,                     # remove single-cell dots
  cols = colors_to_use             # match UMAP colours
) +
  theme_classic() +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

print(vln_cxcr4)

ggsave("Cxcr4_bosteels_violin.png",
       plot = vln_cxcr4, width = 3, height = 4, dpi = 600,
       bg = "transparent")