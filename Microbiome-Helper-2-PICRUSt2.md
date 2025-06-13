**Authors:** Robyn Wright<br>
**Modifications by:** NA<br>
**Based on initial versions by:** NA<br>

> Please note: We think that everything here should work, but we are still testing/developing this so use with caution :)

## Introduction

[PICRUSt2](https://github.com/picrust/picrust2/wiki) (Phylogenetic Investigation of Communities by Reconstruction of Unobserved States) is a tool that predicts the functional capacity of a microbial community based on the taxa that are present in amplicon sequencing data. The first iteration of [PICRUSt](https://www.nature.com/articles/nbt.2676) (Phylogenetic Investigation of Communities by Reconstruction of Unobserved States) was developed by Morgan (and many other collaborators) during his postdoc. This was expanded and improved upon to make [PICRUSt2](https://www.nature.com/articles/s41587-020-0548-6) by [Gavin Douglas](https://www.gavindouglas.ca/), and we have [recently updated the database used by PICRUSt2](https://academic.oup.com/bioinformatics/article/41/5/btaf269/8121151) to improve the functional predictions.

There are several other tools that have also been developed for this purpose, e.g., [Tax4Fun2](https://environmentalmicrobiome.biomedcentral.com/articles/10.1186/s40793-020-00358-7), [Piphillin](https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-019-6427-1) and [PanFP](https://bmcresnotes.biomedcentral.com/articles/10.1186/s13104-015-1462-8). I don't personally have experience including these, so we're going to be focusing on PICRUSt2, however, it's always important to understand the strengths and weaknesses of different bioinformatic tools before choosing which one to use for your own research.

You can see full information on PICRUSt2 [here](https://github.com/picrust/picrust2/wiki), but it includes several key steps (the new database changes these slightly!):
* Placement of sequences into reference phylogenies for bacteria and archaea
* Hidden-state prediction to get 16S copy numbers and Nearest Sequenced Taxon Indices (NSTI) per genome
* Determine the best domain for each sequence (whether they fit best in the bacterial or archaeal reference phylogeny)
* Hidden-state prediction to get trait abundances (usually KOs or EC numbers) per predicted genome
* Combine bacterial and archaeal files from hidden-state prediction
* Predict metagenomes for each sample for each trait
* Infer MetaCyc pathway abundances and coverages (using EC numbers)

These steps can be run separately, but are all wrapped together into a single command for what we'll be running here.

## Requirements

> It is assumed that you have already run through the [Microbiome Helper 2 Amplicon workflow](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Amplicon-SOP-(qiime2%E2%80%90amplicon%E2%80%902025.4)) and have all output files from that analysis.

## Running PICRUSt2

We have much more comprehensive documentation on using and running PICRUSt2 [here](https://github.com/picrust/picrust2/wiki/Quickstart), but if you would just like to run the standard pipeline then you can do so like this:
```
picrust2_pipeline.py -s exports/dna-sequences.fasta -i exports/feature-table.biom -o picrust2_out -p 1
```

