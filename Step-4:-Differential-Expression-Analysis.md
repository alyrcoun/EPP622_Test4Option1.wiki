Find Differentially Expressed Genes and Make Plots using `DeSeq2` in R

`DeSeq2` will find any genes that change between 0h normal and 3h cold. We will then make plots to show how samples group and which genes jump.

### Part 1: Getting Ready for R
```
# Open ISAAC Open OnDemand, click on Interactive Apps tab, and launch RStudio Server 2026
# Fill out the following in the form that pops up 
  Account: ISAAC-UTK0505
  Partition: short
  QOS: short
  Hours: 3
  Cores: 4
  Working directory: /lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2
```
Once RStudio pops up, create a new R Script (Go to File -> New File -> R Script) and save it as `04_deseq2.R` inside `04_deseq2` folder.

Navigate to this working directory in your VSCode Terminal:
```
cd /lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2
```


### Part 2
Run this R Script (`04_deseq2.R`)
```
# 2. Confirm and set your working directory
setwd("/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2")
getwd()

################################################################################
# 3. Load featureCounts files and build the count matrix + sample metadata
################################################################################

# Find all 6 count files in ../03_featureCounts (matches *..counts.txt)
count_files <- list.files("../03_featureCounts", pattern = "\\.counts\\.txt$",
                          full.names = TRUE)
count_files

# Strip folder path and "..counts.txt" so sample names are clean (e.g., "Col_0h_rep1")
sample_names <- gsub("\\.+counts\\.txt$", "", basename(count_files))
sample_names

# Read only the count column (last column) from each sample's file
count_list <- lapply(count_files, function(f) {
  tab <- read.table(f, header = TRUE, sep = "\t", row.names = 1,
                    comment.char = "#", check.names = FALSE)
  tab[[ncol(tab)]]
})

# Combine into one gene-by-sample table and add gene IDs as row names
count_matrix <- as.data.frame(count_list)
colnames(count_matrix) <- sample_names
rownames(count_matrix) <- rownames(read.table(count_files[1], header = TRUE, sep = "\t",
                                              row.names = 1, comment.char = "#",
                                              check.names = FALSE))

# Ensure all counts are integers for DESeq2
count_matrix[] <- lapply(count_matrix, as.integer)
head(count_matrix)

# Save combined raw counts matrix
write.csv(count_matrix, file = "combined_counts_matrix.csv")

# Build metadata table directly from sample names ("0h" = reference control, "3h" = cold stress)
samples <- data.frame(
  sample_id = sample_names,
  time      = factor(sub("^Col_(0h|3h)_rep[0-9]+$", "\\1", sample_names), levels = c("0h", "3h")),
  replicate = factor(sub("^Col_(0h|3h)_rep([0-9]+)$", "\\2", sample_names)),
  row.names = sample_names
)

# Sanity check: metadata rows must match count matrix columns
stopifnot(all(samples$sample_id == colnames(count_matrix)))
samples

################################################################################
# 4. Run DESeq2 Differential Expression (3h Cold vs. 0h Control)
################################################################################

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData   = samples,
  design    = ~ time
)

dds <- DESeq(dds)

# Explicit contrast: 3h Cold Stress relative to 0h Control (alpha = 0.05)
res <- results(dds, alpha = 0.05, contrast = c("time", "3h", "0h"))
summary(res)

# Order all genes by smallest adjusted p-value (padj), then largest fold change
res_ord <- as.data.frame(res[order(res$padj, -abs(res$log2FoldChange)), ])
write.csv(res_ord, file = "star_featurecounts_results.csv")

# Filter for significant DEGs (padj < 0.05 and |log2FoldChange| > 1) and save
res_sig <- res_ord %>%
  filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1)
write.csv(res_sig, file = "star_featurecounts_sig_results.csv")

cat("Significant DEGs (padj < 0.05 & |log2FC| > 1):", nrow(res_sig), "\n")
cat("Upregulated at 3h cold:", sum(res_sig$log2FoldChange > 1), "\n")
cat("Downregulated at 3h cold:", sum(res_sig$log2FoldChange < -1), "\n")

################################################################################
# 5. Generate & Save Required Diagnostic & Result Plots
################################################################################

# Variance-stabilizing transformation (VST) for visualization
vsd <- vst(dds)

# Plot A: Dispersion Estimates
png("01_dispersion_plot.png", width = 1800, height = 1500, res = 300)
plotDispEsts(dds, main = "DESeq2 Dispersion Estimates")
dev.off()

# Plot B: PCA Plot (checks sample clustering by treatment)
pca_plot <- plotPCA(vsd, intgroup = "time") +
  theme_bw() +
  ggtitle("PCA: Arabidopsis Col-0 Cold Stress (0h vs 3h)")
ggsave("02_PCA_plot.png", pca_plot, width = 6, height = 5, dpi = 300)

# Plot C: MA Plot
png("03_MA_plot.png", width = 1800, height = 1500, res = 300)
plotMA(res, ylim = c(-12, 12), main = "MA Plot: 3h Cold vs. 0h Control (alpha = 0.05)")
dev.off()

# Plot D: Volcano Plot
volcano_plot <- EnhancedVolcano(
  res_ord,
  x = "log2FoldChange",
  y = "padj",
  lab = rownames(res_ord),
  pCutoff = 0.05,
  FCcutoff = 1,
  title = "3h Cold Stress vs. 0h Control",
  subtitle = "Thresholds: padj < 0.05, |log2FoldChange| > 1"
)
ggsave("04_volcano_plot.png", volcano_plot, width = 8, height = 7, dpi = 300)

# Plot E: Single-gene normalized counts plot for CBF3 (AT4G25480)
png("05_CBF3_counts_plot.png", width = 1600, height = 1400, res = 300)
plotCounts(dds, gene = "gene-AT4G25480", intgroup = "time", main = "CBF3 (AT4G25480) Normalized Counts")
dev.off()

# Plot F: Heatmap of Top 20 Significant DEGs (by padj and |log2FoldChange|)
top20_genes <- rownames(res_sig)[1:20]
mat <- assay(vsd)[top20_genes, ]
mat <- mat - rowMeans(mat)
png("06_top20_heatmap.png", width = 1800, height = 2200, res = 300)
pheatmap(mat, cluster_rows = TRUE, show_rownames = TRUE, cluster_cols = TRUE,
         main = "Top 20 Significant Cold-Responsive Genes (VST)")
dev.off()

################################################################################
# 6. Helper for Reflection Question 1: Check COR & CBF Genes in Top 200 DEGs
################################################################################

top200 <- head(res_ord, 200)
cor_cbf_ids <- c(
  "gene-AT4G25490", # CBF1
  "gene-AT4G25470", # CBF2
  "gene-AT4G25480", # CBF3
  "gene-AT5G51990", # CBF4
  "gene-AT2G42540", # COR15A
  "gene-AT2G42530", # COR15B
  "gene-AT5G42900", # COR27
  "gene-AT4G33980", # COR28
  "gene-AT1G20440", # COR47
  "gene-AT5G52310", # COR78 / RD29A
  "gene-AT5G15970"  # COR6.6 / KIN2
)

cor_cbf_hits <- top200[rownames(top200) %in% cor_cbf_ids, ]
print(cor_cbf_hits)
write.csv(cor_cbf_hits, file = "top200_COR_CBF_genes.csv")
