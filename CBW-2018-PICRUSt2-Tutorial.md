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

### Citations

### Exploring input files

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

**Plot NSTI values in R**

## Metagenome pipeline

```
metagenome_pipeline.py
```

## Pathway inference



