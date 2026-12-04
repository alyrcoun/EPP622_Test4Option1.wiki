### One Step Past: Top 50 DEGs Heatmap

Here is a clustered heatmap of the top 50 differentially expressed genes (06_top50_heatmap.png). This plot shows us how the samples and top genes group together. Just like the experimental design, the samples split cleanly into two groups. All three 3h cold-stressed replicates (Col_3h_rep1–3) cluster on the left. All three 0h controls (Col_0h_rep1–3) cluster on the right. Almost every gene in the top 50 (49 out of 50) is strongly upregulated after 3 hours of cold stress. For example, CBF2 (AT4G25470) and COR47 (AT1G20440) are upregulated while only one gene (AT1G04770) is downregulated.

![alt](url)
<img width="1800" height="2200" alt="06_top50_heatmap" src="https://github.com/user-attachments/assets/111fedc8-317a-445d-841f-2948fee0d370" />

**Interpretation Notes:**
Samples group together by treatment. All 3h cold reps cluster together on the left and all 0h control reps cluster together on the right. The cold treatment is what caused the changes in expression of the genes, not random differences between reps.

49/50 genes jump from low expression at 0h (blue) to high expression after 3 hrs of the cold treatment (orange/red), including two known cold stress response genes CBF2 (AT4G25470) and COR47 (AT1G20440).

AT1G04770 gene seen at the very top looks like an outlier because it drops from a higher expression at 0h to lower expression at 3h. This is most likely due to sorting by p-value so the top 50 list grabbed 49 genes that turned on and then this single gene that turned off putting it on its own branch with opposite colors.


