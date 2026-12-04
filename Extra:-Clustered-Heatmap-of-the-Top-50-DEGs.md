### One Step Past: Top 50 DEGs Heatmap

Navigate to `04_deseq2` directory:
```
cd /lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2
```
Write this R script in RStudio Server 2026 (If logged out, reference steps for ISAAC Open OnDemand listed in previous page)
```
# We are plotting a Heatmap of Top 50 Significant DEGs (by padj and |log2FoldChange|)
# Grab the gene IDs of the top 50 most significant genes
top50_genes <- rownames(res_sig)[1:50]
# Pull their transformed expression values and subtract each gene's average so colors show high vs. low expression
mat50 <- assay(vsd)[top50_genes, ]
mat50 <- mat50 - rowMeans(mat50)
# Open a PNG file, draw a clustered heatmap of those top 50 genes across all 6 samples and save
png("06_top50_heatmap.png", width = 1800, height = 3200, res = 300)
pheatmap(mat, cluster_rows = TRUE, show_rownames = TRUE, cluster_cols = TRUE,
         main = "Top 50 Significant Cold-Responsive Genes (VST)")
dev.off()
```
Here is a clustered heatmap of the top 50 differentially expressed genes (06_top50_heatmap.png). This plot shows us how the samples and top genes group together. Just like the experimental design, the samples split cleanly into two groups. All three 3h cold-stressed replicates (Col_3h_rep1–3) cluster on the left. All three 0h controls (Col_0h_rep1–3) cluster on the right. Almost every gene in the top 50 (49 out of 50) is strongly upregulated after 3 hours of cold stress. For example, CBF2 (AT4G25470) and COR47 (AT1G20440) are upregulated while only one gene (AT1G04770) is downregulated.

![alt](url)
<img width="1800" height="2200" alt="06_top50_heatmap" src="https://github.com/user-attachments/assets/111fedc8-317a-445d-841f-2948fee0d370" />

**Interpretation Notes:**
Samples group together by treatment. All 3h cold reps cluster together on the left and all 0h control reps cluster together on the right. The cold treatment is what caused the changes in expression of the genes, not random differences between reps.

49/50 genes jump from low expression at 0h (blue) to high expression after 3 hrs of the cold treatment (orange/red), including two known cold stress response genes CBF2 (AT4G25470) and COR47 (AT1G20440).

AT1G04770 gene seen at the very top looks like an outlier because it drops from a higher expression at 0h to lower expression at 3h. This is most likely due to sorting by p-value so the top 50 list grabbed 49 genes that turned on and then this single gene that turned off putting it on its own branch with opposite colors.


