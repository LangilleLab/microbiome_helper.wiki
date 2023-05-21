These are answers for the [2023 ICG bioinformatics workshop](https://www.impactt-microbiome.ca/bioinformatics-workshop/) running from May 24th-25th with access to Acenet servers.

**Authors:** Robyn Wright, Monica Alvaro Fuss and Morgan Langille

The answers shown here are for the [Microbiome analysis using QIIME2 with 16S data](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-analysis-using-QIIME2-with-16S-data) and the [Microbial diversity metrics and data visualization with QIIME2](https://github.com/LangilleLab/microbiome_helper/wiki/Microbial-diversity-metrics-and-data-visualization-with-QIIME2).

## Microbiome analysis using QIIME2 with 16S data

**Question 1: How many samples are there?**

We have 12 samples. The raw data folder contains one fastq.gz file for each set of the forward and reverse sequences (labelled R1 and R2, respectively) for each of the samples (BBxxx).

**Question 2: Into what group(s) are the samples classified?**

The samples are classified into two different groups: either bulk or rhizosphere soil and forest or managed sites.

**Question 3: What would happen if you ran this exact command on V4/V5-amplified sequences?**

`Cutadapt` will only trim reads that match the specified primer sequence. Therefore, most reads would be discarded because we are including the `--p-discard-untrimmed` option. 

**Question 4: How long are our forward reads? Why are there no reverse reads in our file?**

The forward read median length is 405 nucleotides. There are no reverse reads because forward and reverse reads were merged into one sequence during read joining. 

**Question 5: What would be a good cut-off?** 

There is no one right answer for this question, but a nice and round cut-off length of 400 nucleotides is good enough to maintain a proper balance between depth and quality. 

**Question 6: What is the mean sequencing depth per sample after denoising?**

The mean sequencing depth (frequency) across all denoised samples is 10,777 reads. 

**Question 7: Which sample has the least reads?**

Sample BB203 has the lowest sequencing depth (7,397 reads).

**Question 8: What is the maximum sequencing depth across all samples?**

The final maximum sequencing depth is 11,536 reads.


## Microbial diversity metrics and data visualization with QIIME2

**Question 1: What is a good rarefaction depth for diversity analysis?**

A cut-off of 4,000 reads will be sufficient: the curve plateaus around this depth and we won't exclude any samples.

**Question 2: are there any significant differences in alpha diversity between any of our metadata categories?**

There are significant differences in richness and phylogenetic diversity between forest and managed environment samples. There are no significant differences between bulk and rhizosphere soil. 

**Question 3: which metadata category appears to provide more separation in the beta diversity PCoA plots?**

This is hard to say just by looking at the Emperor plots provided by QIIME2, but the forest/managed category appears to exhibit more distinct separation. You could verify this by exploring the `beta-group-significance` command within the `diversity` plugin.

**Question 4: can you identify any patterns between the metadata groups?**

Because stacked barcharts are limited in their analytical capabilities, it is hard to discern anything except very obvious patterns.

**Question 5: Does ANCOM identify any differentially abundant taxa between any of the metadata groups? If so, which one(s)?**

ANCOM does not identify any taxa as differentially significant between bulk and rhizosphere soils, but three ASVs are identified as differentially abundant between forest and managed environments. You can look up the identity of each ASV in the taxonomy.tsv file. 