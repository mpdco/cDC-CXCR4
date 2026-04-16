# Load libraries
library(DESeq2)
library(tidyverse)
library(ggrepel)
library(biomaRt)

setwd("~/Bioinformatics/MPC272_Exploration CXCR4 datasets/Costa_CXCR4_bulk/")

# Load count matrix
costa_counts_raw <- read.delim("Costa_featurecounts.txt", comment.char = "#", check.names = FALSE)
counts <- costa_counts_raw[, -c(2:6)]  # remove metadata columns
rownames(counts) <- counts$Geneid
counts <- counts[, -1]  # remove Geneid column

# Clean up column names
colnames(counts) <- basename(colnames(counts))
colnames(counts) <- gsub("_L004_R1_001\\.namesorted\\.bam$", "", colnames(counts))

# Load metadata
metadata <- read.delim("Costa_Maier_metadata.tsv") %>% filter(dataset == "Costa")
counts <- counts[, metadata$sample_id]

# CPM filtering: keep genes with CPM > 1 in at least half the samples
dge <- edgeR::DGEList(counts = counts)
keep <- rowSums(edgeR::cpm(dge) > 1) >= (ncol(counts) / 2)
filtered_counts <- counts[keep, ]

# Create DESeq2 object
dds <- DESeqDataSetFromMatrix(
  countData = round(filtered_counts),
  colData = metadata,
  design = ~ group
)

# Run DESeq
dds <- DESeq(dds)

# Get results (unshrunken)
res_unshrunken <- results(dds, contrast = c("group", "CXCR4_hi", "CXCR4_lo"))

# Apply LFC shrinkage
res <- lfcShrink(dds, contrast = c("group", "CXCR4_hi", "CXCR4_lo"), res = res_unshrunken, type = "ashr")
# Combine into dataframe and recover baseMean
res_df <- as.data.frame(res) %>%
  rownames_to_column("gene_id") %>%
  mutate(base_mean = res_unshrunken$baseMean[match(gene_id, rownames(res_unshrunken))])

# Annotate genes using biomaRt
mart <- useEnsembl("ensembl", dataset = "mmusculus_gene_ensembl", mirror = "useast")
mapping <- getBM(
  attributes = c("ensembl_gene_id", "mgi_symbol"),
  filters = "ensembl_gene_id",
  values = res_df$gene_id,
  mart = mart
)

# Join mapping
res_df <- left_join(res_df, mapping, by = c("gene_id" = "ensembl_gene_id")) %>%
  mutate(gene = ifelse(mgi_symbol == "", gene_id, mgi_symbol))

# Force pvalue and padj to be numeric (and remove any weird attributes)
res_df$pvalue <- as.numeric(res_df$pvalue)
res_df$padj <- as.numeric(res_df$padj)

# Save full table
write.table(res_df, "DEG_Costa_CXCR4_hi_vs_lo_DESeq2.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# Genes to label in volcano plot
genes_to_label <- c("Top2a", "Il12b", "Ccl5", "Mki67","Cd274", "Slfn5", "Ccr2", "Ccr7","Fscn1","Cxcr4")

# Plotting DF (filtering only for display base mean > 500)
plot_df <- res_df %>%
  filter(!is.na(padj)) %>%
  mutate(
    padj_plot = pmax(padj, .Machine$double.xmin),      # avoid -log10(0)
    label_group = dplyr::case_when(
      #gene %in% genes_to_label           ~ "highlight", # red
      log2FoldChange > 1                 ~ "genes_up",  # orange
      log2FoldChange < -1                ~ "genes_down",# blue
      TRUE                               ~ "other"      # grey
    )
  ) %>%
  filter(base_mean > 100)

# Volcano plot
volcano_plot <- ggplot(plot_df, aes(x = log2FoldChange, y = -log10(padj_plot), color = label_group)) +
  scale_x_continuous(limits = c(-2, 4), breaks = seq(-2, 4, 1)) +
  scale_y_continuous(limits = c(0, 250), breaks = seq(0, 250, 50)) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray80") +
  geom_point(shape = 16, size = 1.2, alpha = 0.8) +
    geom_text_repel(
    data = filter(plot_df, gene %in% genes_to_label),
    aes(label = gene),
    size = 5,
    color = "black",
    max.overlaps = Inf,
    segment.size = 0.5,
    segment.color = "black",
    box.padding = 0.4,
    point.padding = 0.4,
    force = 40,                # stronger repelling
    min.segment.length = 0    # draw lines even if labels are very close
  ) +
  scale_color_manual(values = c(
    #"highlight" = "firebrick1",
    "other"     = "grey",
    "genes_down"= "deepskyblue3",
    "genes_up"  = "orangered2"
  )) +
  coord_cartesian(xlim = c(-3, 4)) +
  theme_minimal() +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black"),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    panel.grid = element_blank(),
    panel.border = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    plot.title = element_text(hjust = 0.6)
  ) +
  labs(
    title = "CXCR4hi vs. CXCR4lo cDC1",
    x = expression(log[2]*"(CXCR4hi/CXCR4lo)"),
    y = expression(-log[10]*"(padj)")
  )

print(volcano_plot)


ggsave("volcano_Costa_DESeq2.pdf", plot = volcano_plot, width = 5, height = 4)

##### Defining CXCR4_hi gene signature
CXCR4_hi_signature <- res_df %>%
  filter(log2FoldChange > 1.5, padj < 0.01, baseMean > 500) %>%
  arrange(desc(log2FoldChange)) %>%
  unique()

top_20_signature <- CXCR4_hi_signature[1:20, ]
top_20_genes <- top_20_signature$gene

# Write to a plain text file, one gene per line
write.table(top_20_genes, file = "CXCR4hi_top20_signature.txt",
            quote = FALSE, row.names = FALSE, col.names = FALSE)

# Generating another file that lists top 20 genes excluding mitotic genes
# corresponding to "top/left" genes in maier scatterplot. 
mitotic_genes <- read.table("CXCR4hi_mitotic_genes.txt", header = FALSE, stringsAsFactors = FALSE)$V1
CXCR4_hi_signature_filtered <- res_df %>%
  filter(
    log2FoldChange > 1.5,
    padj < 0.01,
    baseMean > 500,
    !(gene %in% mitotic_genes)
  ) %>%
  arrange(desc(log2FoldChange)) %>%
  distinct(gene, .keep_all = TRUE)

CXCR4hi_top_20_filtered_signature <- CXCR4_hi_signature_filtered %>%
  slice(1:20) %>%
  pull(gene)

write.table(
  CXCR4hi_top_20_filtered_signature,
  file = "CXCR4hi_top20_filtered_signature.txt",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

### Normalised counts table
# Get normalized counts (non-log) for all genes
norm_counts <- counts(dds, normalized = TRUE) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("ensembl_gene_id")

# Add gene symbols
norm_counts <- norm_counts %>%
  left_join(mapping, by = c("ensembl_gene_id" = "ensembl_gene_id")) %>%
  mutate(gene = ifelse(is.na(mgi_symbol) | mgi_symbol == "", ensembl_gene_id, mgi_symbol)) %>%
  dplyr::select(gene, everything(), -mgi_symbol)

# Save as a tab-delimited file
write.table(
  norm_counts,
  file = "CXCR4_Costa_normalised_counts.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


