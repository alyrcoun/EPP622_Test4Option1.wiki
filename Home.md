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


### Step 1: Project Setup and Quality Check
```
# Make a directory for this project in ISAAC.
cd /lustre/isaac24/proj/UTK0505/epp_622
mkdir rnaseq
# Navigate to that directory
cd rnaseq
# Make a subdirectory for the first step
mkdir 01_fastqc
```
Optional:
```
# Set up all subdirectories in one step
mkdir -p 01_fastqc 02_star 03_featureCounts 04_deseq2 05_go logs

# Open the first subdirectory
cd 01_fastqc
```
Make sure the right software is installed:
```
conda create -n rnaseq multiqc fastqc star
conda activate rnaseq
```

Slurm it up! Use the isaac slurm system to run `fastqc` and `multiqc`:
```
# Make sure you are in the right working directory
/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/rnaseq/01_fastqc
# Create a slurm script in nano
nano 01_fastqc.qsh
# Write the following script
#!/bin/bash
#SBATCH --job-name fastqc
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=alyrcoun@utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# Make an output directory
mkdir -p fastqc_output

# Run fastqc on all files
fastqc --outdir ./fastqc_output -t 4 /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/*.fastq.gz

# Summarize with multiqc
multiqc ./fastqc_output
```
Save, exit nano, submit:
```
sbatch 01_fastqc.qsh
```
Check the queue for progress:
```
squeue -u alyrcoun
```
This job took about 15 minutes.
Once done, secure copy the files to your laptop and view the results!
```
# Open a new terminal to transfer the `.html` files from the cluster to your local directory
scp alyrcoun@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/rnaseq/01_fastqc/*.html .
# Copy the multiqc report
scp alyrcoun@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/rnaseq/01_fastqc/multiqc_report.html .
```
File path after `scp` to my laptop:
```
/mnt/c/Users/alyrcoun/epp_622/test4/multiqc_report.html
```


#### MultiQC Results and Summary
Note: There is only a `MultiQC` report for raw reads as they did not need trimming. 
```
Mean Quality Scores: Q39-40 across all 150 bp
Per Sequence Quality Scores: Q38-40 so no filtering required
Per Sequence GC: Single peak at 46%. No contamination
Per Base N: 0 so no failed basecalls
Overrepresented sequences: less than 1% in all 12 shows us that there is no rRNA carryover or adapter dimer
Adapter Content: less than 0.1% means trimming is not needed.
```

| Sample | Read pairs | Total reads | Read length | %GC | Verdict |
| --- | --- | --- | --- | --- | --- |
| Col_0h_rep1 | 26.0 M | 52.0 M | 150 bp | 46.0 | Pass |
| Col_0h_rep2 | 26.4 M | 52.8 M | 150 bp | 46.0 | Pass |
| Col_0h_rep3 | 24.9 M | 49.8 M | 150 bp | 46.0 | Pass |
| Col_3h_rep1 | 26.9 M | 53.8 M | 150 bp | 46.0 | Pass |
| Col_3h_rep2 | 28.5 M | 57.0 M | 150 bp | 46.0 | Pass |
| Col_3h_rep3 | 25.1 M | 50.2 M | 150 bp | 46.0 | Pass |




### Step 2: Alignment & Mapping Statistics