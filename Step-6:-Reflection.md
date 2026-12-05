### Question 1
Within your list of top DEGs, what is the log 2 fold expression between normal and cold stress for COR and CBF? (See figure 9 in the paper) Are the COR and CBF up or down regulated in the cold stressed samples? (To answer, look at the top 200 DEGs, not just the top 20. You can check your output csv file.)
#### Answer:
Out of my top 200 DEGs, four CBF and COR genes show strong positive log2 fold changes (big jumps in expression) between normal (Oh) and cold stress (3h):
* **`gene-AT4G25480` (*CBF3*):** `log2FoldChange = 9.63`
* **`gene-AT4G25470` (*CBF2*):** `log2FoldChange = 9.49`
* **`gene-AT1G20440` (*COR47*):** `log2FoldChange = 2.22`
* **`gene-AT5G52310` (*COR78*):** `log2FoldChange = 1.86`

These log2 fold change values confirm that expression at 3 hours is much higher than at 0 hours. Both the expression data in Fig. 8 and the working model in Fig. of Ding et al. (2022) show strong upregulation of CBF and COR genes during cold stress and are consistent with my findings. 


### Question 2
Walk through your mapping qc and `featureCounts` output. From STAR, what fraction of reads mapped uniquely, unmapped, and multimapped? Is anything in those numbers a red flag, and how would you know? For `featureCounts`, what percent of reads have features (assigned), unassigned due to multimapping, unassigned due to lack of a feature, and unassigned due to ambiguity? What do each of these categories mean? Is anything in those numbers a red flag, and how would you know?
#### Answer: 
STAR uniquely mapped 97.3–97.5% of read pairs to the Arabidopsis TAIR10.1 genome, left 1.5–1.6% unmapped, and multimapped 1.0–1.1%. High unmapped or multimapping rates would signal contamination or poor sequencing quality. Our 0.1–0.2% mismatch rate and unique mapping well above the 80–85% threshold confirm there are no red flags.

For `featureCounts`, 96.18–96.50% of reads were assigned to genes, 2.52–2.83% were unassigned due to multimapping, 0.53–0.72% were unassigned due to lack of a feature, and 0.26–0.28 were unassigned due to ambiguity
* **Assigned:** The read mapped cleanly to one annotated gene
* **Unassigned - Multimapping:** The read matched multiple locations in the genome
* **Unassigned - No Features:** The read mapped outside any annotated gene boundary.
* **Unassigned - Ambiguity:** The read overlapped two or more overlapping genes at once
Having over 96% assigned reads and under 1% unannotated reads proves the mRNA library is clean. No red flags here!


### Question 3:
Look at your PCA or sample-distance plot. Do the samples group by treatment? If a replicate misbehaves in an RNASeq analysis, what would you do about it in a real project and what are the consequences of dropping it?
#### Answer:
The samples clearly group by treatment on the PCA plot with the 0h reps on the left side and the 3h cold-stressed reps all clustered together on the right. 
I can't speak from experience but RNAseq studies usually recommend checking sample labels and QC reports first to catch mix-ups or bad sequencing runs when a replicate looks off. Running DESeq2 with and without that sample shows if it skews the gene list. A replicate should only be dropped when a clear technical mistake turns up because cutting it leaves just two samples per group. Smaller group sizes lower statistical power and make missing real gene changes much more likely.


### Question 4
Counting reads per gene requires an annotation. Name one specific way your annotation choice (its completeness, how it handles isoforms, how reads on feature boundaries are assigned) could change which genes come out significant.
#### Answer:
Counting at the whole gene level with the TAIR10.1 genomic_modified.gff file merged all exons and introns for a locus into one interval. Reads from different splice isoforms all got lumped into one total count instead of being tracked separately. If one isoform goes up during cold stress and another goes down then their counts can cancel out and hide a significant gene in DESeq2.