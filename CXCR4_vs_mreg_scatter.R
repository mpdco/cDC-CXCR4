# Load libraries
library(tidyverse)
library(ggrepel)
library(RColorBrewer)

setwd("~/Bioinformatics/MPC272_Exploration CXCR4 datasets/Costa_CXCR4_bulk/")

# Load Costa DESeq2 results (CXCR4_hi vs CXCR4_lo)
costa <- read.delim("DEG_Costa_CXCR4_hi_vs_lo_DESeq2.tsv") %>%
  tibble::as_tibble() %>%
  dplyr::select(gene, log2FoldChange) %>%
  dplyr::rename(costa_log2FC = log2FoldChange)

# Load Maier scRNA-seq DEGs (mregDC vs DC1)
maier <- read.csv("DE_mregDC_vs_DC1_20k.csv") %>%
  tibble::as_tibble() %>%
  dplyr::select(gene = X, maier_log2FC = log2_FC)

# Merge datasets on gene symbol
merged <- inner_join(costa, maier, by = "gene")

# Define genes to label
genes_to_label <- c("Il12b", "Cd274", "Ccr7", "Cd40", "Ccl17", "Ccl22", "Fas", "Il4ra", "Pdcd1lg2", "Fscn1", 
                    "Top2a", "Cdc25c", "Mki67")

merged <- merged %>%
  mutate(
    label_group = case_when(
      gene %in% genes_to_label ~ "highlight",  # red
      costa_log2FC > 1 & maier_log2FC > 1 ~ "both_up",  # blue
      TRUE ~ "other"  # grey
    )
  )

# Plot
comparison_plot <- ggplot(merged, aes(x = maier_log2FC, y = costa_log2FC)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray80") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray80") +
  geom_point(size = 2, aes(color = label_group), alpha = 0.6, shape = 16) +
  scale_color_manual(
    values = c("highlight" = "orangered2", "both_up" = "lightsalmon1", "other" = "grey")
  ) +
  geom_text_repel(
   data = merged %>% filter(gene %in% genes_to_label),
    aes(label = gene),
      size = 4.5,
    color = "black",
    max.overlaps = Inf,
    segment.size = 0.2
    ) +
  theme_minimal() +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black"),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    panel.grid = element_blank(),  # removes grid lines
    panel.border = element_blank(), # removes border
    legend.title = element_blank(),
    legend.text = element_blank(),
    plot.title = element_blank(),
    legend.key = element_blank()
  ) +
  labs(
    x = expression(log[2]*"(mregDC / DC1)"),
    y = expression(log[2]*"(CXCR4_hi / CXCR4_lo)")
  )
print(comparison_plot)

# Save
comparison_plot$layers[[1]]$aes_params$shape <- 16
print(comparison_plot)
ggsave("CXCR4hi_vs_mregDC.pdf", plot = comparison_plot, 
       width = 4.5, height = 4,
       bg = "transparent")


###### Running pathway enrichment analysis to infer pathways upregulated
###### in genes in top left quadrant of plot

library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(DOSE)

top_left_genes <- merged %>%
  filter(costa_log2FC > 1, maier_log2FC < 0) %>%
  pull(gene) %>%
  unique()

write(top_left_genes, file = "CXCR4hi_mitotic_genes.txt")

entrez_ids <- bitr(top_left_genes,
                   fromType = "SYMBOL",
                   toType = "ENTREZID",
                   OrgDb = org.Mm.eg.db)

# GO Biological Processes
go_enrich <- enrichGO(gene = entrez_ids$ENTREZID,
                      OrgDb = org.Mm.eg.db,
                      ont = "BP",
                      pAdjustMethod = "BH",
                      pvalueCutoff = 0.05,
                      readable = TRUE)

GSEA_plot <- dotplot(go_enrich, showCategory = 15) + 
  ggtitle("GO enrichment: top-left quadrant genes") +
  xlim(0.1, 0.6) +
  theme(
    plot.margin = unit(c(0, 2.5, 0, 2.5), "cm")  # top, right, bottom, left
  )

print(GSEA_plot)
ggsave("scatter_Costa_vs_Maier_mregDC.png", width = 8, height = 6)
