  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)

setwd("~/Bioinformatics/MPC272_Exploration CXCR4 datasets/Piot mouse DC scRNAseq")

piot <- readRDS("IntegrationTake3_BIS__afterIntegratedAnalysis_SrtObject_res0.4_Object4.rds")

Idents(piot) <- "integrated_snn_res.0.4"

# Optional: inspect cluster sizes
table(Idents(piot))

DefaultAssay(piot) <- "RNA"

# Plot UMAP by clusters
bright_colours <- c(
  "0" = "darkgreen",           # light blue
  "1" = "skyblue",           # light blue
  "2" = "darkolivegreen4", # yellow
  "3" = "orchid4",# lavender
  "4" = "lightpink4", # pink/red
  "5" = "cadetblue4",  # light green
  "6" = "indianred3",   # orange
  "7" = "steelblue4",    # orange
  "8" = "chartreuse4",    # orange
  "9" = "lightsalmon1",    # orange
  "10" = "cadetblue4"    # orange
)

# Match the actual levels to the colors
cluster_levels <- levels(Idents(piot))
colors_to_use <- bright_colours[cluster_levels]

annot_plot <- DimPlot(
  object = piot,
  repel = TRUE,
  label.size = 0,
  label = TRUE,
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
ggsave("annotated_piot_UMAP.png", 
       plot = annot_plot, width = 4, height = 4, dpi = 600,
       bg = "transparent")

# Plot UMAP by gene expression
feature_plot <- FeaturePlot(
  piot, features = "Cxcl9", 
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

# Save featureplot to PNG
ggsave("Cxcl9_piot_UMAP.png", plot = feature_plot, 
       width = 4, height = 4, dpi = 600,
       bg = "transparent")

### Feature plots for CXCR4_hi signature

signature_genes <- readLines("CXCR4hi_top20_filtered_signature.txt")
# Filter genes that are actually present in the Seurat object
signature_present <- signature_genes[signature_genes %in% rownames(piot)]
cat("Using", length(signature_present), "genes out of", length(signature_genes), "in signature.\n")

#Add signature score to Seurat object
piot <- AddModuleScore(piot, features = list(signature_present), name = "CXCR4hiSig")

sig_plot <- FeaturePlot(
  piot, features = "CXCR4hiSig1", 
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
ggsave("CXCR4_hi_sig_piot_UMAP.png", plot = sig_plot, 
       width = 4, height = 4, dpi = 600,
       bg = "transparent")

#### Generate violin plots
# Violin plot for Cxcr4 expression across clusters (Piot et al)
vln_cxcr4_piot <- VlnPlot(
  piot,
  features = "Cxcr4",
  group.by = "integrated_snn_res.0.4",
  pt.size = 0,                   # overlay dots
  cols = colors_to_use             # match UMAP colours
) +
  theme_classic() +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

print(vln_cxcr4_piot)

ggsave("Cxcr4_piot_violin_withdots.png",
       plot = vln_cxcr4_piot, width = 3.5, height = 4, dpi = 600,
       bg = "transparent")

