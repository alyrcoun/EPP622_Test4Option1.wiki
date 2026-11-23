Welcome to the EPP622_Test4Option1: RNA Sequencing wiki!

Project Setup
```
# Make a directory for this project in ISAAC.
cd /lustre/isaac24/proj/UTK0505/epp_622
mkdir rnaseq
# Navigate to that directory
cd rnaseq
# Make a subdirectory for the first step
mkdir 01_fastqc
# Open this subdirectory
cd 01_fastqc
```

Make sure you have the software installed:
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
