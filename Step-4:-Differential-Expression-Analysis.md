Find Differentially Expressed Genes and Make Plots using `DeSeq2` in R

`DeSeq2` finds genes that change between 0h normal and 3h cold. We will make plots to show how samples group and which genes jump.

### Part 1: Getting Ready for R
```
# Open ISAAC Open OnDemand, click on Interactive Apps tab, and launch RStudio Server 2026
# Fill out the following in the form that pops up 
  Account: ISAAC-UTK0505
  Partition: short
  QOS: short
  Hours: 3
  Cores: 4
  Working directory: /lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2
```
Once RStudio pops up, create a new R Script (Go to File -> New File -> R Script) and save it as `04_deseq2.R` inside `04_deseq2` folder.

Navigate to this working directory in your VSCode Terminal:
```
cd /lustre/isaac24/proj/UTK0505/alyrcoun/epp_622/test4/rnaseq/04_deseq2
```

### Part 2
Run this in R 