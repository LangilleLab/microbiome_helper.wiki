We have been continually been updating our SOPs and workflows, and as they are now substantially different than they were at the time of publication and release of Microbiome Helper (2017), we will be working on updating our scripts, SOPs, workflows and tutorials for a second release of Microbiome Helper (i.e., Microbiome Helper 2). 

We will update this page as we work on these different aspects. 

In this, we plan to have:

## Introduction to Unix
* Brief introduction to the command line

## Using AWS instances
* Introduction to Amazon instances and what they are
* Setting up an AWS instance for your analysis

## Tutorial data
* 16S/amplicon Illumina
* 16S/amplicon PacBio
* Metagenome Illumina
* Metagenome PacBio

## Amplicon SOPs
* [Illumina](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Amplicon-SOP-(qiime2%E2%80%90amplicon%E2%80%902024.10))
* PacBio
* [Basic statistics and visualisation](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Amplicon-basic-statistics-and-visualisation-(qiime2%E2%80%90amplicon%E2%80%902024.10))
* Functional prediction with PICRUSt2

## Metagenomics initial pre-processing and QC
* [Metagenomics Standard Operating Procedure Initial Steps](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Metagenomics-Standard-Operating-Procedure-Initial-Steps)

## Metagenomic taxonomic annotation
* Annotation with Kraken2
* Databases used
* Checking coverage of obtained annotations
* Getting a tree for reads

## Metagenomic functional annotation
* MMSeqs2
* CARD RGI
* Linking this with taxonomy
* Obtaining annotations for gene of interest with HMM, including:
    * Making HMMs of gene of interest
    * Running HMMs with single copy genes
    * Normalising output to gene lengths

## MAGs
* MAG assembly, binning, and curation

## Analysis workflow
* Importing either 16S or metagenomics data
* Basic alpha/beta diversity
* Differential abundance with ANCOM, ALDEx2 and MaAsLin2 (and others?)
* Data visualization
* Output R Notebook
* Combining taxonomic/functional visualisations with JarrVis