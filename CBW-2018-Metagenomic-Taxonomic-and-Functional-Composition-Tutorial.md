## CURRENTLY UNDER CONSTRUCTION

This tutorial is for Module 4 of the Canadian Bioinformatics Workshop running from June 5-7 2018 in Toronto.

**Authors**: Gavin Douglas and Morgan Langille

### Table of Contents
* [**Introduction**]()
  * [Teaching objectives]()
  * [Citations]()
  * [Introducing GNU Parallel]()
  * [Exploring raw data]()
* [**Pre-processing**]()
  * [Visualizing read quality]()
  * [Filtering out low-quality reads]()
* [**Generating stratified functional profiles with HUMAnN2**]()
  * [Selecting a functional database]()
  * [Evaluating HUMAnN2 output]()
  * [Basic visualizations of HUMAnN2 output]()
* [**Generating taxonomic profiles with contrasting approaches**]()
  * [Determining marker-based taxonomy with MetaPhlAn2]()
  * [Binning approach teaser: centrifuge]()
  * [Strain-level profiling based on MetaPhlAn2 output]()

## Introduction
The main goal of this tutorial is to introduce students to a maker-based approach to taxonomic profiling (MetaPhlAn2) and to an approach for functional profiling (HUMAnN2). Throughout this tutorial we will emphasize that there is not a one-size-fits-all pipeline for analyzing MGS data. In particular, alternative approaches focusing on assembly and binning will be described in Module 5 of this workshop.

Throughout this tutorial there will be questions that are meant to aid understanding. [The answers are on this page](https://github.com/LangilleLab/microbiome_helper/wiki/CBW-2018-Metagenomic-Taxonomic-and-Functional-Composition-Tutorial-Answers).

### Teaching objectives:
1. Become familiar with raw shotgun metagenomics (MGS) data
2. Learn how to use [GNU Parallel](https://www.gnu.org/software/parallel/) to easily run commands on multiple files
3. Learn common approaches to pre-process MGS data
4. Learn how to generate stratified functional profiles from your MGS data with [HUMAnN2](http://huttenhower.sph.harvard.edu/humann2) and basic ways to visualize this output
5. Learn how to determine MGS taxonomic profiles using two contrasting approaches: (1) [MetaPhlAn2](https://bitbucket.org/biobakery/metaphlan2) and (2) [centrifuge](https://ccb.jhu.edu/software/centrifuge/)
6. Learn how to generate strain-level resolution output for MetaPhlAn2 output with [StrainPhlAn](http://segatalab.cibio.unitn.it/tools/strainphlan/)

### Citations
Properly citing bioinformatic tools is important to ensure that developers are getting the proper recognition. If you use any of the commands in this tutorial for your own work be sure to cite the relevant tools listed below!

* Bowtie2
* centrifuge
* DIAMOND
* GNU Parallel
* HUMAnN2
* kneaddata
* MetaPhlAn2 ([website](https://bitbucket.org/biobakery/metaphlan2), [paper](https://www.nature.com/articles/nmeth.3589.pdf))
* MinPath
* RStudio (*?*)
* StrainPhlAn
* Trimmomatic

### Introducing GNU Parallel
Often in bioinformatics research we need to run files corresponding to different samples through the same pipeline. You might be thinking that you can easily copy and paste commands and change the filenames by hand, but this is problematic for two reasons. Firstly, if you have a large sample size this approach will simply be unfeasible. Secondly, sooner or later you will make a typo! Fortunately, [GNU Parallel](https://www.gnu.org/software/parallel/) provides a straight-forward way to loop over multiple files. This tool provides an enormous number of options: some of the key features will be highlighted below.

### Exploring raw data

## Pre-processing

### Visualizing read quality

### Filtering out low-quality reads

## Generating stratified functional profiles
