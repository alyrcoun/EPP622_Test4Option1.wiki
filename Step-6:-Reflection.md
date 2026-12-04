### Question 1
Within your list of top DEGs, what is the log 2 fold expression between normal and cold stress for COR and CBF? (See figure 9 in the paper) Are the COR and CBF up or down regulated in the cold stressed samples? (To answer, look at the top 200 DEGs, not just the top 20. You can check your output csv file.)
#### Answer:






### Question 2
Walk through your mapping qc and featureCounts output. From STAR, what fraction of reads mapped uniquely, unmapped, and multimapped? Is anything in those numbers a red flag, and how would you know? For featureCounts, what percent of reads have features (assigned), unassigned due to multimapping, unassigned due to lack of a feature, and unassigned due to ambiguity? What do each of these categories mean? Is anything in those numbers a red flag, and how would you know?
#### Answer: 
Across all six samples, 97.3%–97.5% of read pairs mapped uniquely to the *Arabidopsis* TAIR10.1 reference genome, while only 1.0%–1.1% multimapped and 1.5%–1.6% remained unmapped. None of these numbers are red flags. In a typical RNA-Seq experiment, unique alignment rates above 80–85% indicate a clean run, and high unmapped or multimapping rates would point to issues like cross-species contamination, adapter carryover, or poor sequencing quality. Here, the low mismatch rate (0.1%–0.2%), 100.0% proper pairing, and 23.0–26.5 M spliced reads per sample confirm high-quality mRNA libraries with no signs of genomic DNA contamination or sample mix-ups.



### Question 3:
Look at your PCA or sample-distance plot. Do the samples group by treatment? If a replicate misbehaves in an RNASeq analysis, what would you do about it in a real project and what are the consequences of dropping it?
#### Answer:




### Question 4
Counting reads per gene requires an annotation. Name one specific way your annotation choice (its completeness, how it handles isoforms, how reads on feature boundaries are assigned) could change which genes come out significant.
#### Answer:
