## Count Reads per Gene

Now that `STAR` has mapped reads to the reference genome, use `featureCounts` to turn those alignments into actual gene count numbers by comparing the mapped BAM files against the reference annotation file (`.gff`/`.gtf`) and counting how many reads landed on each gene. 

Make sure this is installed before starting:
```
conda activate rnaseq
conda install subread
```
We are going to be working in the `03_featureCounts` folder now:
```
cd /lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/03_featureCounts
```

Write the slurm script in nano:
```
nano featureCounts.qsh
#!/bin/bash
#SBATCH --job-name ftrCnts
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=alyrcoun@utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# Loop through all 6 sorted BAM files created in 02_star
for BAM in /lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/*.bam
do
    # Remove the folder path so only the filename remains (e.g., Col_0h_rep1Aligned.sortedByCoord.out.bam)
    SAMPLE="${BAM##*/}"
    # Remove STAR's suffix so only the clean sample name remains (e.g., Col_0h_rep1)
    SAMPLE="${SAMPLE%Aligned.sortedByCoord.out.bam}"

    # Print the BAM path and clean sample name to slurm log to track progress
    echo "$BAM $SAMPLE"

    # Count how many paired-end reads overlap each annotated gene in the reference file
    featureCounts \
      -p \
      -s 2 \
      -T 8 \
      -t gene \
      -g ID \
      -F GTF \
      -a /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff \
      -o ${SAMPLE}.counts.txt \
      $BAM
done

# Combine all 6 featureCounts summary files into one MultiQC report
multiqc .
```

Save, exit nano, submit, and check queue:
```
sbatch featureCounts.qsh
squeue -u alyrcoun
```
Took 3 minutes.

When that's done running, secure copy to your PC using a new terminal to transfer the `.html` files from the cluster to your local directory
```
scp alyrcoun@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/03_featureCounts/*.html .

# Copy the multiqc report
scp alyrcoun@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/03_featureCounts/multiqc_report.html .
```


### Counting Results & Summary (`featureCounts` + `multiqc`)
Run this if you want to view the MultiQC summary table in your terminal:
```
# Working directory
cd /lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/03_featureCounts
cat multiqc_data/multiqc_featurecounts.txt
# You will get this output
Sample	Total	Assigned	Unassigned_Unmapped	Unassigned_Read_Type	Unassigned_Singleton	Unassigned_MappingQuality	Unassigned_Chimera	Unassigned_FragmentLength	Unassigned_Duplicate	Unassigned_MultiMapping	Unassigned_Secondary	Unassigned_NonSplit	Unassigned_NoFeatures	Unassigned_Overlapping_Length	Unassigned_Ambiguity	percent_assigned
Col_0h_rep1	51984785	50121985	0	0	0	0	0	0	0	1423029	0	0	296437	0	143334	96.41664383145954
Col_0h_rep2	52787823	50917433	0	0	0	0	0	0	0	1428510	0	0	293529	0	148351	96.45677754129017
Col_0h_rep3	49746632	47976867	0	0	0	0	0	0	0	1371563	0	0	264180	0	134022	96.44244257581096
Col_3h_rep1	53781713	51823262	0	0	0	0	0	0	0	1431592	0	0	382630	0	144229	96.35851874037556
Col_3h_rep2	56951896	54961394	0	0	0	0	0	0	0	1433007	0	0	407537	0	149958	96.50494164408504
Col_3h_rep3	50161293	48247435	0	0	0	0	0	0	0	1418732	0	0	362385	0	132741	96.18459197214075
```

### `featureCounts` Summary Table 
| Sample ID | Condition | Assigned | Unassigned: Multimapping | Unassigned: No Features | Unassigned: Ambiguity |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `Col_0h_rep1` | Control (0h, 22°C) | 96.42% | 2.74% | 0.57% | 0.28% |
| `Col_0h_rep2` | Control (0h, 22°C) | 96.46% | 2.71% | 0.56% | 0.28% |
| `Col_0h_rep3` | Control (0h, 22°C) | 96.44% | 2.76% | 0.53% | 0.27% |
| `Col_3h_rep1` | Cold Stress (3h, 4°C) | 96.36% | 2.66% | 0.71% | 0.27% |
| `Col_3h_rep2` | Cold Stress (3h, 4°C) | 96.50% | 2.52% | 0.72% | 0.26% |
| `Col_3h_rep3` | Cold Stress (3h, 4°C) | 96.18% | 2.83% | 0.72% | 0.26% |

#### Interpretation Notes aka `What do these numbers mean??`:
96.18%–96.5% of the mapped reads were successfully assigned to *Arabidopsis* genes which means the mRNA sequencing data is clean and high quality.

All six samples are nearly identical. This is good news as it signals there are no outlier samples that could skew downstream comparisons.

A very small amount of reads (~3.5-3.8%) were uassigned because they mapped to multiple places or were outside annotated gene boundaries. This happens frequently with RNASeq on plants.

## Paths & Output Files
* **Working Directory:** `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/03_featureCounts`
* **Gene Count Files:** `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/03_featureCounts/*..counts.txt`
* **Summary Files:** `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/03_featureCounts/*..counts.txt.summary`
* **featureCounts MultiQC Report:** `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/03_featureCounts/multiqc_report.html`