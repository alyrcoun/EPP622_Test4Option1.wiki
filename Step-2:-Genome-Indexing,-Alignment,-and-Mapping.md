## Step 2: Genome Indexing, Alignment, and Mapping Stats

Find your way back to `02_star` folder
```
cd /lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/rnaseq/02_star
```
### Part 1: Build an index for the reference genome with `STAR`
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


### Part 2: Align each sample's reads to the index. This can use up a lot of memory so request 64Gb.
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


### Part 3: Check mapping statistics with `samtools stats` and generate `MultiQC` report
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
# Open a new terminal to transfer the `.html` files from the cluster to your local directory
scp alyrcoun@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/*.html .

# Copy the multiqc report
scp alyrcoun@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/multiqc_report.html .
```

### Results, Summary, & Evaluation
Alignment & Mapping Summary Table (`STAR` + `Samtools MultiQC`)

| Sample ID | Condition | STAR Total Read Pairs | Samtools Total Seqs (Mapped) | % Properly Paired | Overall % Aligned (STAR) | % Uniquely Aligned (STAR) | % Multimapped (STAR) | % Unmapped (STAR) | Avg Mapped Length | Annotated Splices | Mismatch Rate |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Col_0h_rep1` | Control (0h, 22°C) | 26.0 M | 51.1 M | 100.0% | 98.5% | 97.4% | 1.1% | 1.5% | 287.2 bp | 25.2 M | 0.2% |
| `Col_0h_rep2` | Control (0h, 22°C) | 26.4 M | 51.9 M | 100.0% | 98.4% | 97.3% | 1.1% | 1.6% | 287.7 bp | 25.5 M | 0.1% |
| `Col_0h_rep3` | Control (0h, 22°C) | 24.9 M | 48.9 M | 100.0% | 98.4% | 97.3% | 1.1% | 1.6% | 287.8 bp | 24.0 M | 0.2% |
| `Col_3h_rep1` | Cold Stress (3h, 4°C) | 26.9 M | 52.9 M | 100.0% | 98.4% | 97.3% | 1.1% | 1.6% | 287.1 bp | 24.7 M | 0.2% |
| `Col_3h_rep2` | Cold Stress (3h, 4°C) | 28.5 M | 56.1 M | 100.0% | 98.5% | 97.5% | 1.0% | 1.5% | 288.5 bp | 26.5 M | 0.2% |
| `Col_3h_rep3` | Cold Stress (3h, 4°C) | 25.1 M | 49.3 M | 100.0% | 98.4% | 97.3% | 1.1% | 1.6% | 287.5 bp | 23.0 M | 0.2% |

### Mapping QC Summary
* **Depth & Unique Mapping:** Each sample generated 24.9–28.5 M read pairs (48.9–56.1 M individual reads in `samtools stats`). Overall alignment was 98.4%–98.5%, with **97.3%–97.5% mapping uniquely** to a single location in the TAIR10.1 genome. This is a great result as its well above standard RNA-Seq benchmarks (>80–85%).
* **Low Error & Multimapping:** Only 1.0%–1.1% of reads multimapped which could be due to repeats. Only 1.5%–1.6% were unmapped and there were extremely low mismatch/error rates (0.1%–0.2% in STAR; 0.00% in Samtools).
* **Pairing & Splicing:** 100.0% of mapped pairs aligned in the right orientations. Insert sizes peaked around ~190–200 bp. Around 23.0–26.5 M reads per sample crossed annotated splice junctions which tells us there was no genomic DNA contaminations in mRNA sequencing.

### Reflection for Question 2 
Across all six samples, 97.3%–97.5% of read pairs mapped uniquely to the *Arabidopsis* TAIR10.1 reference genome, while only 1.0%–1.1% multimapped and 1.5%–1.6% remained unmapped. None of these numbers are red flags. In a typical RNA-Seq experiment, unique alignment rates above 80–85% indicate a clean run, and high unmapped or multimapping rates would point to issues like cross-species contamination, adapter carryover, or poor sequencing quality. Here, the low mismatch rate (0.1%–0.2%), 100.0% proper pairing, and 23.0–26.5 M spliced reads per sample confirm high-quality mRNA libraries with no signs of genomic DNA contamination or sample mix-ups.


### Input & Output Paths
* **Working Directory:** `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star`
* **STAR Genome Index:** `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/Star_index` (built from `TAIR10.1` reference genome and `genomic_modified.gff`, `--sjdbOverhang 149`)
* **Sorted BAM Files:**
  * `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/Col_0h_rep1Aligned.sortedByCoord.out.bam`
  * `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/Col_0h_rep2Aligned.sortedByCoord.out.bam`
  * `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/Col_0h_rep3Aligned.sortedByCoord.out.bam`
  * `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/Col_3h_rep1Aligned.sortedByCoord.out.bam`
  * `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/Col_3h_rep2Aligned.sortedByCoord.out.bam`
  * `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/Col_3h_rep3Aligned.sortedByCoord.out.bam`
* **Samtools Stats Files:** `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/*.stats.txt`
* **Alignment MultiQC Report:** `/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/multiqc_report.html`
```
