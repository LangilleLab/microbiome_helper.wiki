<p align="center">
<img width="320" height="320" alt="image" src="https://github.com/user-attachments/assets/4077d461-161b-4157-bd77-1986a0c9df91" />
</p>

We have been continually been updating our SOPs and workflows, and as they are now substantially different than they were at the time of publication and release of Microbiome Helper (2017), we will be working on updating our scripts, SOPs, workflows and tutorials for a second release of Microbiome Helper (i.e., Microbiome Helper 2). The pages that we have linked from this page should be fully functional, but please do be aware that we are still updating them so take note of the commands that you use if you use these pages. Please let us know if you run into any issues. 

The idea is that there will be a lot of different workflows for analyses that we often carry out. These cover both marker gene (e.g. 16S, 18S, ITS as well as others) and metagenomic sequencing. Some parts of this are "core", but some parts will depend on what you want to get from your data and what your questions are. This is not a comprehensive list of all of the options that are out there!! These are some tools that we use the most, but there are many others out there - we encourage you to do your own research and decide which is the best for your purposes. 

<img alt="Amplicon flowchart" src="https://github.com/user-attachments/assets/491e22c7-e8ed-4f5e-98a2-9e041160de9b" />

<img alt="Metagenome flowchart" src="https://github.com/user-attachments/assets/770417f8-1517-4ee4-b8f1-c6faac7c9546" />


> We also plan to make available both an "image" that has all current versions of programs pre-installed and is more-or-less ready to use, as well as instructions on setting up a computing environment for yourself. You can see some previous instructions that we've put together [here](https://github.com/LangilleLab/microbiome_helper/wiki/Setting-up-an-AWS-instance-with-the-CBW-AMI).

## General notes on analysis

**Things you need before starting:**
* A computer/server to do your analyses:
    - See an overview of the computational resources required for various analyses to help decide what you will need
    - If you do not have a computer/server with the resources you need, you can use Amazon Web Services (AWS) instances. We will provide an overview of what these are as well as [instructions for setting up an AWS instance for your analyses that already has the required programs installed](https://github.com/LangilleLab/microbiome_helper/wiki/Setting-up-an-AWS-instance-with-the-CBW-AMI)
    - If you already have a computer/server with the resources required, see the [instructions for setting up environments for analysis/installation of all programs](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Setting-up-environments-for-analysis)
* A basic understanding of how to use the server/computer and run programs from the command line:
    - Introduction to Unix: [Brief introduction to the command line](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Brief-introduction-to-the-command-line)
    - Command line/server basics like using tmux or screen, and scp to copy between the server and local

**If you do not yet have your own data but would like to learn these methods:**
* [Download tutorial data](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Tutorial-data) including:
  * 16S short-read
  * 16S long-read
  * Metagenome short-read
  * Metagenome long-read

## Amplicon/marker gene workflow

* [Marker gene workflow in QIIME2](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Marker-gene-workflow)
    > <b><i>Input:</b></i> raw FASTQ reads (Illumina short-read or PacBio long-read)\
    > <b><i>Output:</b></i> FASTA file containing amplicon sequence variants (ASVs), feature table containing the abundance of ASVs in your samples, phylogenetic tree of your ASVs, taxonomic classifications of ASVs
* [Functional prediction with PICRUSt2](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-PICRUSt2)
    > <b><i>Input:</b></i> FASTA file containing ASVs, feature table containing the abundance of ASVs in your samples\
    > <b><i>Output:</b></i> feature tables containing predicted metagenomic abundances for EC numbers, KOs and MetaCyc pathways in your samples
* [Basic statistics and visualisation in QIIME2](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Amplicon-basic-statistics-and-visualisation)
    > Note that we typically recommend a more custom workflow using R/Python, but this is very quick to run and will give you an overview of the results you can expect with a more thorough analysis.

## Metagenomics workflows

> The workflows used for metagenomics are a lot less standardised than for amplicon, and will depend a lot more on your data characteristics (sequencing depth, environment sampled, host contamination, etc.) as well as what you are interested in (e.g. antimicrobial resistance vs an overview of the taxa in your microbial community). You can see how all of these fit together in the diagram at the top of the page, but our standard analysis pipeline typically involves:
> 1. Initial pre-processing and QC
> 2. Taxonomic annotation of reads with Kraken2 using our RefSeq Complete database (see [our paper](https://www.microbiologyresearch.org/content/journal/mgen/10.1099/mgen.0.000949) for more on choosing a database)
> 3. Functional annotation of reads with MMSeqs2 and the UniRef90 database
> 4. Linking of taxonomic and functional annotations for each read

### Read-based and assembly-based workflows

* [Initial pre-processing and QC](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Metagenomics-initial-Steps) (note that these steps need to be carried out regardless of the other analyses that you wish to carry out)
    > <b><i>Input:</b></i> raw FASTQ files, could be from multiple lanes\
    > <b><i>Output:</b></i> FASTQ files with host/PhiX and low quality sequences removed, both separate for forward and reverse and concatenated

### Read-based workflows

* Metagenomic taxonomic annotation:
    - [Annotation of reads with Kraken2 (and taxonomic profiling with Bracken)](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Annotation-of-reads-with-Kraken2-(and-taxonomic-profiling-with-Bracken))
        > <b><i>Input:</b></i> paired or single-end FASTQ or FASTA files for each sample\
        > <b><i>Output:</b></i> feature table where rows correspond to identified taxa and columns show numbers of reads in each sample, and intermediate files containing taxonomic annotations for each read
    - [Checking coverage of Kraken-obtained annotations with GeCoCheck](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Checking-coverage-of-obtained-annotations)
        > <b><i>Input:</b></i> Kraken-style taxonomic annotations for each read as well as kraken reports\
        > <b><i>Output:</b></i> table containing genome coverage for all taxa identified by Kraken
    - [Taxonomic profiling with MetaPhlAn](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Annotation-with-MetaPhlAn)
        > <b><i>Input:</b></i> paired or single-end FASTQ or FASTA files for each sample\
        > <b><i>Output:</b></i> feature table where rows correspond to identified taxa and columns show numbers of reads in each sample
    - [Taxonomic profiling with Sylph](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Taxonomic-profiling-with-Sylph)
        > <b><i>Input:</b></i> ???\
        > <b><i>Output:</b></i> ???
    - [Getting a phylogenetic tree for metagenome taxonomic annotations](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Getting-a-phylogenetic-taxonomic-tree-(metagenome))
        > <b><i>Input:</b></i> output from Bracken (species-level feature table)\
        > <b><i>Output:</b></i> phylogenetic trees for bacteria and archaea within your samples along with summary files showing which taxa from your samples are in the trees
* Metagenomic functional annotation:
    - [Annotation of reads with MMSeqs2](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Annotation-of-reads-with-MMSeqs2)
    - [Annotation of reads/contigs with CARD RGI](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Annotation-of-reads-contigs-with-CARD-RGI)
        > <b><i>Input:</b></i> paired or single-end FASTQ or FASTA files for each sample\
        > <b><i>Output:</b></i> tables showing the AMR genes identified within your samples
    - [Linking functions with taxonomy](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Linking-functions-with-taxonomy)
* [Combined taxonomic and functional annotation with HUMAnN](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Functional-profiling-with-HUMAnN)
    > Note that we do not recommend using the taxonomic annotations from this workflow outside of very well characterised environments such as the human gut, however, it is probably the most straight-forward of these analyses\
    > <b><i>Input:</b></i> paired or single-end FASTQ or FASTA files for each sample\
    > <b><i>Output:</b></i> MetaPhlAn output (as above) along with functional annotation feature tables

### Assembly-based workflows

* [MAG assembly, binning, and curation with Anvi'o](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-MAG-assembly,-binning,-and-curation-with-Anvi'o)
    > Note that once you have constructed contigs, you can apply many of the read-based methods to these for taxonomic/functional annotation, but be aware that not all reads from your initial samples will be able to be assembled into contigs

### More advanced/custom analyses

* [Making Kraken2 and Bracken databases](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Making-Kraken2-and-Bracken-databases)
* [Obtaining annotations for gene of interest with HMM](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Functional-annotation-of-metagenomic-reads-with-HMMs)
    > <b><i>Input:</b></i> FASTA file containing multiple representatives of your gene of interest, reads, contigs or genomes of interest that you want to search for your gene of interest in\
    > <b><i>Output:</b></i> number of hits to your gene of interest within your reads/contigs/genomes

## Downstream/statistical analysis workflow

[Full workflow](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Analysis-workflow-in-R):
* Importing data:
    * 16S
    * Metagenomics taxonomic data
    * Functional data (predictions or metagenomic annotations)
    * Stratified data
* Overview of samples:
    * Basic stacked bar plots
    * Heatmaps
    * Phylogenetic trees
    * Including fundamentals of adding plots together? (e.g. ordering by taxa so that a heatmap will appear in the same order as the tree and can be linked?)
* Alpha/beta diversity:
    * Alpha diversity metrics and visualisation
    * Beta diversity metrics and visualisation - ordination vs others e.g. heatmap or dendrogram
    * Look at taxonomic contributions to function
* Differential abundance:
    * ANCOM
    * ALDEx
    * MaAsLin
    * Corncob
    * radEmu
* [Longitudinal analysis](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Longitudinal-Analysis)
* Output R Notebook
* Combining taxonomic/functional visualisations with JarrVis

## Other useful things

* Downloading reads from SRA
* Uploading reads to SRA (or ENA)