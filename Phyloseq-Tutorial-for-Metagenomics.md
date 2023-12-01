**Author:** [Ben Fisher](mailto:benfisher@dal.ca)


## Table of Contents

* 
* 
* 
* 
* [Preparing data for Phyloseq with kraken-biom](https://github.com/LangilleLab/microbiome_helper/wiki/Phyloseq-Tutorial-for-Metagenomics/preparing-data-for-phyloseq-with-kraken-biom)


## Introduction
The purpose of this tutorial is to familiarize you with basic functionality of the R programming language, the RStudio integrated development environment, and some tools commonly used for bioinformatic analyses, including **Phyloseq**. Phyloseq is powerful R package that facilitates the interactive and reproducible analysis of microbial community data. This tutorial is designed to be run in RStudio, either via the server or local desktop release. This workflow picks up following the last steps of the [Metagenomics (taxonomic annotation)](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(taxonomic-annotation;-IMPACTT-2022)#4-generating-taxonomic-profiles-with-kraken2--bracken) tutorial.

### Teaching Objectives
* Learn to use basic functions in R
* Learn to format data for Phyloseq
* Learn about Phyloseq objects and how to use them
* Evaluate alpha and beta diversity with Phyloseq
* Compute summary statistics for diversity metrics

### Bioinformatic Tool Citations
* kraken-biom ([website](https://github.com/smdabdoub/kraken-biom))
* R/RStudio ([website](http://www.posit.co/))
* devtools <sup>*</sup> ([CRAN](https://cloud.r-project.org/web/packages/devtools/index.html))
* Phyloseq <sup>*</sup> ([Bioconductor](https://bioconductor.org/packages/release/bioc/html/phyloseq.html)/[website](https://joey711.github.io/phyloseq/)/[paper](https://doi.org/10.12688/f1000research.8986.2))
* Vegan <sup>*</sup> ([CRAN](https://cran.r-project.org/web/packages/vegan/index.html)/[website](https://github.com/vegandevs/vegan))
* Tidyverse <sup>*</sup> ([CRAN](https://cran.r-project.org/web/packages/tidyverse/index.html)/[website](https://www.tidyverse.org/)/[paper](https://joss.theoj.org/papers/10.21105/joss.01686))
* PairwiseAdonis <sup>*</sup> ([website](https://github.com/pmartinezarbizu/pairwiseAdonis))

<sup>*</sup> _Indicates that this is an R package._

## Setup
### Downloading and Configuring RStudio

First download the latest version of R for your operating system, then download RStudio. The Instructions to do so are found [here on the Posit website](https://posit.co/download/rstudio-desktop/).

### Downloading the tutorial data

Run the following commands to obtain the tutorial data. This is the same data that is used in our previous [Metagenomics (taxonomic annotation; IMPACTT 2022)](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(taxonomic-annotation;-IMPACTT-2022)) tutorial, so you may already have it! _Note that the metagenome_tutorial.tar.gz archive is approximately 31GB in size_
```
wget -O metagenome_tutorial.tar.gz https://www.dropbox.com/sh/cn06suaq77di9sf/AADpERJGxme7xfON-rLoOE2Oa/metagenome_tutorial.tar.gz?dl=1
tar -xvf metagenome_tutorial.tar.gz
rm metagenome_tutorial.tar.gz
```
This code does the following:
1. Downloads the .tar.gz archive from the source (dropbox) using `wget`, with the `-O` flag specifying the output directory.
2. Extracts the files contained within the .tar.gz archive. This will create a separate `~/metagenome_tutorial` folder in the directory where the archive was downloaded. This is similar to "unzipping" a file.
3. Removes the .tar.gz file after its contents have been extracted. This is because we now have the `~/metagenome_tutorial` folder and all of its contents, so the .tar.gz archive is no longer necessary!

### Setting up your conda environment

#### If you followed the previous tutorial:
You should already have miniconda installed and an environment called `taxonomic`. After ensuring that you are not already within an active conda environment, activate the `taxonomic` environment using:
```
conda activate taxonomic
```

#### If you did not follow the previous tutorial:
_If you do not have miniconda installed, you must first so by following the instructions for your operating system [here](https://docs.conda.io/projects/miniconda/en/latest/)_

_With conda installed, run the following commands:_
```
conda config --add channels bioconda
conda config --add channels conda-forge
conda create --name taxonomic
```
_Now you can activate the conda environment with:_
```
conda activate taxonomic
```
_Then, install the packages necessary for this tutorial from the **bioconda** channel._
```
conda install -c bioconda kraken2
conda install -c bioconda bracken
```

#### Install kraken-biom
We must now add a new package, `kraken-biom` to the `taxonomic` environment. Inside the activated conda environment, install the package with:
```
pip install kraken-biom
```
_(see the_ `kraken-biom` _[GitHub](https://github.com/smdabdoub/kraken-biom#installation) for other installation options)._


## Preparing data for Phyloseq with `kraken-biom`

`kraken-biom` creates [BIOM-format](https://biom-format.org/) tables from [Kraken](http://ccb.jhu.edu/software/kraken/)/[Bracken](https://ccb.jhu.edu/software/bracken/) output. By default, the Kraken/Bracken `.kreport` file format is not supported by Phyloseq's import functions. `kraken-biom` and the BIOM format makes it easy to translate your experiment's data into a format that Phyloseq can readily use.


