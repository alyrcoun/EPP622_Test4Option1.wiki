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
/mnt/c/Users/alyrcoun/epp_622/test4/01_multiqc_report.html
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




### Step 2: Genome Indexing, Alignment, and Mapping

Find your way back to `02_star` folder
```
cd /lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/rnaseq/02_star
```
#### Part 1: Build an index for the reference genome with `STAR`
```
# Create a slurm script in nano
nano star_index.qsh
# Write the following script
#!/bin/bash
#SBATCH --job-name star_index
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=alyrcoun@utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# Make a folder to hold the STAR genome index files
mkdir -p star_index

# Build a searchable map of the reference genome and gene locations
STAR \
--runMode genomeGenerate \
--genomeDir ./star_index \
--genomeFastaFiles /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/GCA_000001735.2_TAIR10.1_genomic.fna \
--runThreadN 8 \
--genomeSAindexNbases 12 \
--sjdbGTFfile /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff \
--sjdbGTFtagExonParentTranscript Parent \
--sjdbGTFtagExonParentGene gene \
--sjdbGTFtagExonParentGeneName locus_tag \
--sjdbOverhang 149
```
Save, exit nano, submit, and check the queue:
```
sbatch star_index.qsh
squeue -u alyrcoun
```
This job took about 2 minutes.


#### Part 2: Align each sample's reads to the index. This can use up a lot of memory so request 64Gb.
```
# Write a nano script for this job
nano star.qsh
#!/bin/bash
#SBATCH --job-name star
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=alyrcoun@utk.edu
#SBATCH --mem=64G

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# Go through each sample's read 1 file
for R1 in /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/*1.fastq.gz
do
    # Swap _1.fastq for _2.fastq to find the matching read 2 file
    R2="${R1/_1.fastq/_2.fastq}"

    # Build a short sample name.
    # Step 1: ${VAR##*/} removes everything up to and including the last "/", i.e. remove path
    # Step 2: ${VAR%pattern} removes "pattern" from the END, leaving just the sample name
    SAMPLE="${R1##*/}"
    SAMPLE="${SAMPLE%_1.fastq.gz}"

    echo "$R1 $R2 $SAMPLE"
    
    $ Line up the paired reads against the genome index and save sorted BAM file
    STAR \
     --genomeDir ./star_index \
     --readFilesIn $R1 $R2 \
     --readFilesCommand zcat \
     --outFileNamePrefix ${SAMPLE}. \
     --outSAMtype BAM SortedByCoordinate \
     --runThreadN 8 \
     --outTmpDir ./tmp_${SAMPLE}
done
```
Save, exit nano, submit, and check queue:
```
sbatch star.qsh
squeue - u alyrcoun
```
This ended up taking about 40 minutes.


#### Part 3: Check mapping statistics with `samtools stats` and generate `MultiQC` report
Pro tip: Make sure `samtools` is downloaded into the conda `rnaseq` environment
If not, install:
```
conda install -c bioconda samtools
```
```
# Write a nano script for this job
nano samtools_stats.qsh
#!/bin/bash
#SBATCH --job-name=samtools_stats
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=01:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=alyrcoun@utk.edu

# Activate conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# Go through each sorted BAM file created by STAR
for BAM in *.Aligned.sortedByCoord.out.bam
do
    # Get the sample name by removing .Aligned.sortedByCoord.out.bam from the end
    SAMPLE="${BAM%.Aligned.sortedByCoord.out.bam}"

    # Save mapping stats for each sample to a text file
    samtools stats "$BAM" > "${SAMPLE}.stats.txt"
done
```
Save, exit nano, submit, and check queue:
```
sbatch samtools_stats.qsh
squeue -u alyrcoun
```
Ran for ~ 8 minutes total

Combine the STAR logs and `samtools stats` in this folder into one MultiQC report. 
```
multiqc .

# Once done, secure copy the files to your laptop and view the results
```
# Open a new terminal to transfer the `.html` files from the cluster to your local directory
scp alyrcoun@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/*.html .
# Copy the multiqc report
scp alyrcoun@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/multiqc_report.html .
# File path after copying to laptop
/mnt/c/Users/alyrcoun/epp_622/test4/02_multiqc_report.html
```
#### MultiQC Results Summary
All samples aligned cleanly with 0.00% error rates.
Nearly every read matched the Arabidopsis genome, and 97.3%–97.5% mapped to one single, exact gene location. Only ~1.1% mapped to multiple places (usually repetitive DNA or gene families), and only ~1.5% didn't map at all. For RNA-Seq, anything above 80–85% unique alignment is great—97%+ is textbook quality.

### Step 3: Count Reads per Gene

Use `featureCounts` to count how many reads landed on each gene