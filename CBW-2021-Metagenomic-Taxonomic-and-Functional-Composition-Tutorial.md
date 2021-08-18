This tutorial is for the 2021 Canadian Bioinformatics Workshop running from X - X.

**Authors**: Jacob Nearing and Morgan Langille

This tutorial has been adapted from the previous 2018 version written by Morgan Langille and Gavin Douglas.

### Table of Contents

## Introduction

The main goal of this tutorial is to introduce students to different approaches for the taxonomic profiling and functional profiling or metagenomic data from microbiome samples. Throughout this tutorial we will emphasize that there is not a one-size-fits-all pipeline for analyzing MGS data. For example some individuals may opt to examine their data using a marker-based approach such as MetaPhlAn3 while others may opt to use a kmer based strategy such as Kraken2+Braken. Furthermore, in a subsequent module in this workshop students will also learn about another approach for examine microbiome data using metagenomic assembly and binning.

Throughout this tutorial there will be questions are aimed at helping students understand the various steps in reference based metagenomic profiling. [The answers are found on this page]

### Teaching Objectives
1. Become familiar with raw shotgun metagenomics data
2. Learn how to use [GNU Parallel](https://www.gnu.org/software/parallel/) to easily run commands on multiple files
3. Learn common approaches to pre-processing MGS data
4. Learn how to generate taxonomic profiles from your MGS data using both kmer based strategies [Kraken2]() + [Braken]().
5. Learn how to generate functional profiles using MMseqs2 in combination with Kraken2.

### Bioinformatic tool citations
Properly citing bioinformatic tools is important to ensure that developers are getting the proper recognition. If you use any of the commands in this tutorial for your own work be sure to cite the relevant tools listed below!

* **Bowtie2** ([website](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml), [paper](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3322381/))
* **FASTQC** ([website](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/))
* **GNU Parallel** ([website](https://www.gnu.org/software/parallel/), [paper](https://www.usenix.org/system/files/login/articles/105438-Tange.pdf))
* **kneaddata** ([website](https://bitbucket.org/biobakery/kneaddata/wiki/Home))
* **Microbiome Helper** ([website](https://github.com/LangilleLab/microbiome_helper/wiki), [paper](http://msystems.asm.org/content/2/1/e00127-16))
* **MinPath** ([website](http://omics.informatics.indiana.edu/MinPath/), [paper](http://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1000465))
* **Kraken2** ([website](https://ccb.jhu.edu/software/kraken2/), [paper](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1891-0)
* **Bracken** ([website](https://ccb.jhu.edu/software/bracken/), [paper](https://peerj.com/articles/cs-104/)
* MMseqs2** ([website](https://github.com/soedinglab/mmseqs2), [paper](https://www.nature.com/articles/nbt.3988)

### Activate conda environment
[Anaconda] or for short conda is a power tool used to managed different environments within your computer. Many bioinformatic tools can be installed using conda as it can significantly reduce the amount of leg work required when setting up the proper dependencies and versioning of tools. As such in this tutorial we have included a conda environment that contains all of the required bioinformatic tools for this tutorial!

You can activate this environment using the following command:

```
conda activate X
```
