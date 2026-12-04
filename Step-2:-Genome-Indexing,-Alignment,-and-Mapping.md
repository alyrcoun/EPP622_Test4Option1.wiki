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