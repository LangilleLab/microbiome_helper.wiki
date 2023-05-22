This tutorial is for the [2023 ICG bioinformatics workshop](https://www.impactt-microbiome.ca/bioinformatics-workshop/) running from May 24th-25th with access to Acenet servers.

**Authors**: Robyn Wright and Morgan Langille

## Table of Contents

1. Running Kraken2 using batch job submission

2. Running Bracken

3. Visualizing the results using Phyloseq in R

4. Optional additional material

# Introduction

Usually the first steps in metagenome analysis would involve: (1) Quality control - checking that all of the reads are of sufficient quality to use in our analysis - and primer trimming - removal of any of the primers/adapters used in sequencing; (2) removal of unwanted reads - we usually check that there are no PhiX reads left over from the sequencing (usually added into Illumina sequencing runs for internal quality control) and may also remove any host-associated reads, for example, in human studies we would usually remove reads that map to the human genome; and (3) joining of the forward and reverse reads. Both of the first two steps can be performed using Kneaddata. The third step could be with a program that checks for matches between the reads, but as metagenome reads often don't have a large - or any - overlap, we may just simply concatenate the reads together. We don't have time for these steps in todays workshop, but you can read/work through a [previous workshop that we ran](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(taxonomic-annotation;-IMPACTT-2022)) for a more complete overview of metagenome sequencing analysis. 

First go to Jupyter Lab and open up a terminal session (go to the launcher and click 'Terminal').

The first thing that we will do is give ourselves access to the data, which is currently in a shared area of the servers by running this:
```{bash}
ln -s ~/projects/def-sponsor00/SHARED/microbiome_metagenome/* .
```


# Running Kraken2 using batch job submission

# Running Bracken

# Visualizing the results using Phyloseq in R

# Optional additional material