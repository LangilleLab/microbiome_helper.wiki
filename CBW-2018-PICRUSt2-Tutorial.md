## CURRENTLY UNDER CONSTRUCTION

This tutorial is for Module 3 of the Canadian Bioinformatics Workshop running from June 5-7 2018 in Toronto.

**Authors**: Gavin Douglas and Morgan Langille

### Table of Contents
* [**Introduction**]()
  * [Teaching objectives]()
  * [Citations]()
  * [Exploring input files]()
* [**Read placement**]()
* [**Hidden-state prediction**]()
* [**Metagenome prediction**]()
* [**Pathway-level inference**]()
* [**Ordination example in R**]()

## Introduction
Throughout this tutorial there will be questions that are meant to aid understanding. [The answers are on this page](https://github.com/LangilleLab/microbiome_helper/wiki/CBW-2018-PICRUSt2-Tutorial-Answers).

### Teaching objectives

1. Run and understand major steps of PICRUSt2 workflow.
2. Understand how to assess the prediction quality based on NSTI values.
3. Understand what files PICRUSt2 outputs and what the abundances in each one refer to.

### Citations

### Exploring input files

Two input files are required to run PICRUSt2: (1) a FASTA file of each study sequence and (2) the abundance of each study sequence in each sample. The workflow will work with _any_ sequences that can be reliably placed in the reference tree (which is based on 16S rRNA genes by default), but typically users will input either the representative sequences of OTUs or amplicon sequence variants (ASVs).

These two files are in the ```input_files``` folder. You can take a peak at each file with the ```less``` command. You can also see how many lines there in the sequence table with this command:

```
wc -l input_files/ASV_abun.tsv
```

There are 100 sequences in this table (the first line is the header!)

**QUESTION:** How could you check how many sequences are in the FASTA file (```input_files/ASVs.fna```)?

## Read placement

```
place_seqs.py -s input_files/ASVs.fna -o tutorial.tre --threads 4 --out_dir place_seqs_tmp
```

**Look at JPLACE file - point out that each sequence can be placed in multiple places and has an associated likelihood.**

## Hidden-state prediction

```
hsp.py -i 16S -n -t tutorial.tre -o 16S_predicted -m mp --seed 163
```

```
hsp.py -i EC -t tutorial.tre -o EC_predicted -p 4 -m mp --seed 163
```

**Plot NSTI values in R and choose cut-off (which will be added to below command).**

## Metagenome pipeline

```
metagenome_pipeline.py -i input_files/ASV_abun.tsv -f EC_predicted.tsv -m 16S_predicted.tsv -p 4
```

## Pathway inference

```
run_minpath.py -i metagenome_out/pred_metagenome_strat.tsv -m /home/gavin/github_repos/picrust_repos/picrust2/MinPath/ec2metacyc_picrust_prokaryotic.txt -p 4 --intermediate minpath_out -o minpath_out
```

## Ordination example


