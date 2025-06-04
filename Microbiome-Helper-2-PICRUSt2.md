**Authors:** Robyn Wright<br>
**Modifications by:** NA<br>
**Based on initial versions by:** NA<br>

> Please note: We think that everything here should work, but we are still testing/developing this so use with caution :)

## Introduction

[PICRUSt2](https://github.com/picrust/picrust2/wiki) (Phylogenetic Investigation of Communities by Reconstruction of Unobserved States) is a software for predicting functional abundances based only on marker gene sequences. You can check out the paper that introduced PICRUSt2 [here](https://www.nature.com/articles/s41587-020-0548-6) and our recent Application Note introducing our updated database [here](https://academic.oup.com/bioinformatics/article/41/5/btaf269/8121151). 

## Requirements

> It is assumed that you have already run through the [Microbiome Helper 2 Amplicon workflow](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Amplicon-SOP-(qiime2%E2%80%90amplicon%E2%80%902025.4)) and have all output files from that analysis.

## Running PICRUSt2

We have much more comprehensive documentation on using and running PICRUSt2 [here](https://github.com/picrust/picrust2/wiki/Quickstart), but if you would just like to run the standard pipeline then you can do so like this:
```
picrust2_pipeline.py -s exports/dna-sequences.fasta -i exports/feature-table.biom -o picrust2_out -p 1
```

