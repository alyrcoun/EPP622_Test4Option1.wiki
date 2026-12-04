## Step 3: Count Reads per Gene

Use `featureCounts` to count how many reads landed on each gene.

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

# Run star on each of the sequence sets
for BAM in /lustre/isaac24/proj/UTK0505/alyrcoun/rnaseq/02_star/*bam
do

    # Build a short sample name. ../02_star/Col_0h_rep1Aligned.sortedByCoord.out.bam
    # Step 1: ${VAR##*/} removes everything up to and including the last "/", i.e. remove path
    # Step 2: ${VAR%pattern} removes "pattern" from the END, leaving just the sample name
    SAMPLE="${BAM##*/}"
    SAMPLE="${SAMPLE%Aligned.sortedByCoord.out.bam}"

    echo "$BAM $SAMPLE"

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
```

Save, exit nano, submit, and check queue:
```
sbatch featureCounts.qsh
squeue -u alyrcoun
```
Once the job is complete, you can `multiqc` the results
```
multiqc .

# Once done, secure copy to your PC using a new terminal to transfer the `.html` files from the cluster to your local directory
scp alyrcoun@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/*.html .

# Copy the multiqc report
scp alyrcoun@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/02_star/multiqc_report.html .

# File path after copying to laptop
/mnt/c/Users/alyrcoun/epp_622/test4/04_multiqc_report.html
```

### MultiQC Results Summary
