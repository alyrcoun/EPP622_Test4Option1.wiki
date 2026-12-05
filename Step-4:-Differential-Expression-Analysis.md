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


### Part 2: R Script
Run this R Script in R (`04_deseq2.R`)
```
# Tell R where to find all the packages
.libPaths(c("/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/R"))

# Load the R packages needed for cleaning up data, DESeq2 stats, heatmaps, volcano plots, and general plotting
library(tidyverse)
library(tximport)
library(GenomicFeatures)
library(txdbmaker)
library(pheatmap)
library(DESeq2)
library(apeglm)
library(EnhancedVolcano)
library(ggpubr)

# Set the active working directory in R and print it to the R console (double-checking correct location)
setwd("/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2")
getwd()

################################################################################
# PART 1: Load featureCounts files and build the count table + sample metadata
################################################################################

# Search the 03_featureCounts folder and make a list of all 6 file paths ending in ".counts.txt"
count_files <- list.files("../03_featureCounts", pattern = "\\.counts\\.txt$",
                          full.names = TRUE)

# Print the 6 file paths to confirm R found all of your sample files
count_files

# Strip folder path and "..counts.txt" so only clean sample names remain (e.g., "Col_0h_rep1")
sample_names <- gsub("\\.+counts\\.txt$", "", basename(count_files))
sample_names

# Loop through each of the 6 files, skip the '#' header line, and grab ONLY the last column (the read counts)
count_list <- lapply(count_files, function(f) {
  tab <- read.table(f, header = TRUE, sep = "\t", row.names = 1,
                    comment.char = "#", check.names = FALSE)
  tab[[ncol(tab)]]
})

# Combine into one gene-by-sample table and label columns with sample names
count_matrix <- as.data.frame(count_list)
colnames(count_matrix) <- sample_names

# Read the gene IDs from the first file and assign them as row names 
rownames(count_matrix) <- rownames(read.table(count_files[1], header = TRUE, sep = "\t",
                                              row.names = 1, comment.char = "#",
                                              check.names = FALSE))

# Force every number in the table to be a whole integer for DESeq2
count_matrix[] <- lapply(count_matrix, as.integer)
# Preview rows to make sure it looks right
head(count_matrix)
# Save the combined raw count table to a CSV file in 04_deseq2 folder
write.csv(count_matrix, file = "combined_counts_matrix.csv")

# Build a metadata table linking each sample name to its timepoint ("0h" or "3h") and replicate number ("1", "2", or "3")
# Setting levels = c("0h", "3h") tells DESeq2 that "0h" is the baseline control group
samples <- data.frame(
  sample_id = sample_names,
  time      = factor(sub("^Col_(0h|3h)_rep[0-9]+$", "\\1", sample_names), levels = c("0h", "3h")),
  replicate = factor(sub("^Col_(0h|3h)_rep([0-9]+)$", "\\2", sample_names)),
  row.names = sample_names
)

# Sanity check: metadata rows must match column order of count table
stopifnot(all(samples$sample_id == colnames(count_matrix)))
# Print the metadata table to verify 0h and 3h are labeled correctly
samples

################################################################################
# PART 2: Run DESeq2 Differential Expression (3h Cold vs. 0h Control)
################################################################################

# Package count table, sample metadata, and experimental formula (~ time) into a single DESeq2 object
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData   = samples,
  design    = ~ time
)
# Run the main DESeq2 statistical pipeline (normalizes for sequencing depth, estimates gene variability, and tests for differences)
dds <- DESeq(dds)

# Explicit contrast: 3h Cold Stress relative to 0h Control (alpha = 0.05)
res <- results(dds, alpha = 0.05, contrast = c("time", "3h", "0h"))

# Print summary showing which genes went up, went down, or didn't have enough reads
summary(res)

# Sort all genes from most statistically significant (smallest padj) to least significant, then largest fold change
res_ord <- as.data.frame(res[order(res$padj, -abs(res$log2FoldChange)), ])
write.csv(res_ord, file = "star_featurecounts_results.csv")

# Filter the sorted table down to ONLY statistically significant genes (padj < 0.05) with at least a 2-fold change (|log2FC| > 1)
res_sig <- res_ord %>%
  filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1)
write.csv(res_sig, file = "star_featurecounts_sig_results.csv")

# Print the exact counts of total, upregulated, and downregulated significant genes to the console
cat("Significant DEGs (padj < 0.05 & |log2FC| > 1):", nrow(res_sig), "\n")
cat("Upregulated at 3h cold:", sum(res_sig$log2FoldChange > 1), "\n")
cat("Downregulated at 3h cold:", sum(res_sig$log2FoldChange < -1), "\n")

################################################################################
# PART 3: Generate & Save Diagnostic and Result Plots
################################################################################

# Variance-stabilizing transformation (VST)
# Transform raw counts onto a stabilized log-like scale so highly expressed genes don't influence the plots
vsd <- vst(dds)
# -----------------------------------------------------------------------------------------------------------------------------------------
# Plot A: Dispersion Estimates
# Open a PNG file, draw the DESeq2 gene dispersion plot to check model fit, then close/save the file
png("01_dispersion_plot.png", width = 1800, height = 1500, res = 300)
plotDispEsts(dds, main = "DESeq2 Dispersion Estimates")
dev.off()
# -----------------------------------------------------------------------------------------------------------------------------------------
# Plot B: PCA Plot 
# Checks most variable genes(sample) to see if 0h and 3h replicates cluster separately
pca_plot <- plotPCA(vsd, intgroup = "time") +
  theme_bw() +
  ggtitle("PCA: Arabidopsis Col-0 Cold Stress (0h vs 3h)")
ggsave("02_PCA_plot.png", pca_plot, width = 6, height = 5, dpi = 300)
# -----------------------------------------------------------------------------------------------------------------------------------------
# Plot C: MA Plot
# Open a PNG file and draw an MA plot to show fold change vs. average expression (blue dots = significant), and save it
png("03_MA_plot.png", width = 1800, height = 1500, res = 300)
plotMA(res, ylim = c(-12, 12), main = "MA Plot: 3h Cold vs. 0h Control (alpha = 0.05)")
dev.off()
# -----------------------------------------------------------------------------------------------------------------------------------------
# Plot D: Volcano Plot
# Plots statistical significance against magnitude of change (log2FoldChange)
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
# Save the Volcano plot as a high-res PNG image
ggsave("04_volcano_plot.png", volcano_plot, width = 8, height = 7, dpi = 300)
# -----------------------------------------------------------------------------------------------------------------------------------------
# Plot E: CBF3 (AT4G25480) single-gene normalized counts plot
# Open a PNG file, plot normalized read counts for cold-response gene (CBF3 / AT4G25480) across samples and save 
png("05_CBF3_counts_plot.png", width = 1600, height = 1400, res = 300)
plotCounts(dds, gene = "gene-AT4G25480", intgroup = "time", main = "CBF3 (AT4G25480) Normalized Counts")
dev.off()

################################################################################
# PART 4: Check COR & CBF Cold-Response Genes in Top 200 DEGs (Reflection Q1)
################################################################################

# Take the top 200 most significant genes from sorted results table
top200 <- head(res_ord, 200)

# Define a list of known Arabidopsis cold-regulated (COR) and CBF transcription factor gene IDs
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

# Filter top 200 genes to pull out any matching COR or CBF genes
cor_cbf_hits <- top200[rownames(top200) %in% cor_cbf_ids, ]

# Print those matching COR/CBF rows to the console to read their log2FoldChange and padj values
print(cor_cbf_hits)

# Save those COR/CBF results to a separate CSV file for easy reference
write.csv(cor_cbf_hits, file = "top200_COR_CBF_genes.csv")
```

Run this in local terminal when R script finishes running:
```
scp alyrcoun@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2/*.png .
```

## Outputs/Results

### DESeq2 Differential Expression Summary
Filtered using `padj < 0.05` and `|log2FoldChange| > 1` (`Col_3h` vs. `Col_0h`):

| Category | Filter Criteria | Gene Count |
| :--- | :--- | :---: |
| **Total Significant DEGs** | `padj < 0.05` & `\|log2FoldChange\| > 1` | 1,553 |
| **Upregulated in Cold (`Col_3h`)** | `padj < 0.05` & `log2FoldChange > 1` | 1,119 |
| **Downregulated in Cold (`Col_3h`)** | `padj < 0.05` & `log2FoldChange < -1` | 434 |

### Key Cold-Response (*COR* / *CBF*) Genes in Top 200 DEGs

| Gene ID | Common Name | `baseMean` | `log2FoldChange` | `lfcSE` | `stat` | `pvalue` | `padj` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `gene-AT4G25470` | *CBF2* (*DREB1C*) | 16,302.83 | 9.49 | 0.23 | 41.63 | 0.00 | 0.00 |
| `gene-AT1G20440` | *COR47* | 30,396.30 | 2.22 | 0.06 | 38.51 | 0.00 | 0.00 |
| `gene-AT5G52310` | *COR78* (*RD29A*) | 8,977.30 | 1.86 | 0.08 | 22.76 | 1.03e-114 | 1.36e-112 |
| `gene-AT4G25480` | *CBF3* (*DREB1A*) | 12,053.86 | 9.63 | 0.43 | 22.45 | 1.21e-111 | 1.54e-109 |

### PCA and Volcano Plots

![alt](url)
<img width="1800" height="1500" alt="02_PCA_plot" src="https://github.com/user-attachments/assets/45b87f8b-ce7c-46e2-955a-f30d176b1c5c" />

![alt](url)
<img width="2400" height="2100" alt="04_volcano_plot" src="https://github.com/user-attachments/assets/a9488973-bbb7-4cc8-87e5-bf176880b873" />

**PCA plot:** shows samples separating into two distinct clusters along PC1
* On the left, `Col_0h` control reps are grouped together.
* On the right, `Col_3h` cold-treated replicates are grouped together.
* Now we know our reps are consistent and that the 3hr cold treatment drives the main differences in gene expression.

**VOLCANO plot:** graphs all 33,245 Arabidopsis genes by how much their activity changed (left-to-right) and how reliable that change is (bottom-to-top)
* Red dots represent the 1, 119 upregulated genes and the 434 downregulated genes that responsed to cold stress.


## Paths & Output Files
* **Working Directory:** `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2`
* **Combined Counts Matrix:** `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2/combined_counts_matrix.csv`
* **Full DEG Results Table:** `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2/star_featurecounts_results.csv`
* **Significant DEGs Results Table:** `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2/star_featurecounts_sig_results.csv`
* **Diagnostic & Result Plots:**
  * PCA Plot: `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2/02_PCA_plot.png`
  * Volcano Plot: `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2/04_volcano_plot.png`
 