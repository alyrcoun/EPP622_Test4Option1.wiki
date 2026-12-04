### One Step Past: Top 50 DEGs Heatmap

We are going to make a clustered heatmap of the top 50 differentially expressed genes. Why? This plot will show how the samples and the top genes group together.

If you have been logged out of R in ISAAC Open OnDemand, open a new session:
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
Once RStudio pops up, create a new R Script (Go to File -> New File -> R Script) and save it as `04_deseq2_heatmap.R` inside `04_deseq2` folder.

Make sure you are in this working directory in your VSCode Terminal:
```
cd /lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2
```

Run this R script (`04_deseq2_heatmap.R`)
```
# Point R to the class library folder and load packages
.libPaths(c("/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/R"))
library(DESeq2)
library(pheatmap)

# Set working directory to 04_deseq2 folder
setwd("/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2")
getwd()

# We already saved counts matrix and significant DEGs table so all we have to do is read back
count_matrix <- read.csv("combined_counts_matrix.csv", row.names = 1)
res_sig      <- read.csv("star_featurecounts_sig_results.csv", row.names = 1)

# Rebuild the sample metadata and DESeqDataSet
samples <- data.frame(
  sample_id = colnames(count_matrix),
  time      = factor(sub("^Col_(0h|3h)_rep[0-9]+$", "\\1", colnames(count_matrix)), levels = c("0h", "3h")),
  row.names = colnames(count_matrix)
)
dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = samples, design = ~ time)

# Run VST (no need to re-run DESeq())
vsd <- vst(dds)

# Grab the gene IDs of the top 50 most significant genes
top50_genes <- rownames(res_sig)[1:50]
# Pull the transformed expression values and subtract each gene's average so colors show high vs. low expression
mat50 <- assay(vsd)[top50_genes, ]
mat50 <- mat50 - rowMeans(mat50)

# Open a PNG file, draw a clustered heatmap of those top 50 genes across all 6 samples and save
png("06_top50_heatmap.png", width = 1800, height = 2200, res = 300)
pheatmap(mat50, cluster_rows = TRUE, show_rownames = TRUE, cluster_cols = TRUE,
         main = "Top 50 Significant Cold-Responsive Genes (VST)")
dev.off()
```

Just like the experimental design, the samples split cleanly into two groups. All three 3h cold-stressed replicates (Col_3h_rep1–3) cluster on the left. All three 0h controls (Col_0h_rep1–3) cluster on the right. Almost every gene in the top 50 (49 out of 50) is strongly upregulated after 3 hours of cold stress. For example, CBF2 (AT4G25470) and COR47 (AT1G20440) are upregulated while only one gene (AT1G04770) is downregulated.

![alt](url)
<img width="1800" height="2200" alt="06_top50_heatmap" src="https://github.com/user-attachments/assets/a09e2854-fecb-41b3-a3a8-eb72a34bb05a" />


**Interpretation Notes:**
Samples group together by treatment. All 3h cold reps cluster together on the left and all 0h control reps cluster together on the right. The cold treatment is what caused the changes in expression of the genes, not random differences between reps.

49/50 genes jump from low expression at 0h (blue) to high expression after 3 hrs of the cold treatment (orange/red), including two known cold stress response genes CBF2 (AT4G25470) and COR47 (AT1G20440).

AT1G04770 gene seen at the very top looks like an outlier because it drops from a higher expression at 0h to lower expression at 3h. This is most likely due to sorting by p-value so the top 50 list grabbed 49 genes that turned on and then this single gene that turned off putting it on its own branch with opposite colors.

### Paths
* **Clustered Heatmap:** /lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2/06_top50_heatmap.png