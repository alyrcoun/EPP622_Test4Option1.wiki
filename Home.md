## Welcome to the EPP622_Test4Option1: RNA Sequencing wiki!

**Dataset:** *Arabidopsis thaliana* Col-0, cold stress time course (0 h vs 3 h)

**Source paper:** Ding Y., Yang H., Wu S., Fu D., Li M., Gong Z., Yang S. (2022) *CPK28-NLP7 module integrates cold-induced Ca²⁺ signal and transcriptional reprogramming in Arabidopsis.* **Sci. Adv. 8(26): eabn7901.** DOI: [10.1126/sciadv.abn7901](https://doi.org/10.1126/sciadv.abn7901)

**Data accession:** NCBI BioProject **PRJNA815365** (RNA-seq + ChIP-seq)

Sample metadata table:
| Sample ID | BioProject | Genotype | Treatment | Timepoint | Rep | 
| --- | --- | --- | --- | --- | --- |
| Col_0h_rep1 | PRJNA815365 | Col-0 (WT) | Control, no cold | 0 h | 1 |
| Col_0h_rep2 | PRJNA815365 | Col-0 (WT) | Control, no cold | 0 h | 2 | 
| Col_0h_rep3 | PRJNA815365 | Col-0 (WT) | Control, no cold | 0 h | 3 | 
| Col_3h_rep1 | PRJNA815365 | Col-0 (WT) | Cold, 4 °C | 3 h | 1 | 
| Col_3h_rep2 | PRJNA815365 | Col-0 (WT) | Cold, 4 °C | 3 h | 2 | 
| Col_3h_rep3 | PRJNA815365 | Col-0 (WT) | Cold, 4 °C | 3 h | 3 | 





### Step 3: Count Reads per Gene

Use `featureCounts` to count how many reads landed on each gene