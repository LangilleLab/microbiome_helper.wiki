**Author:** [Ben Fisher](mailto:benfisher@dal.ca)


## Table of Contents



## Introduction
The purpose of this tutorial is to familiarize you with basic functionality of the R programming language, the RStudio integrated development environment, and some tools commonly used for bioinformatic analyses, including **Phyloseq**. Phyloseq is powerful R package that facilitates the interactive and reproducible analysis of microbial community data. This tutorial is designed to be run in RStudio, either via the server or local desktop release.

### Teaching Objectives
* Learn to use basic functions in R
* Learn to format data for Phyloseq
* Evaluate alpha and beta diversity with Phyloseq
* Compute summary statistics for diversity metrics

### Bioinformatic Tool Citations
* R/RStudio ([website](http://www.posit.co/))
* devtools <sup>*</sup> ([CRAN](https://cloud.r-project.org/web/packages/devtools/index.html))
* Phyloseq <sup>*</sup> ([Bioconductor](https://bioconductor.org/packages/release/bioc/html/phyloseq.html)/[website](https://joey711.github.io/phyloseq/)/[paper](https://doi.org/10.12688/f1000research.8986.2))
* Vegan <sup>*</sup> ([CRAN](https://cran.r-project.org/web/packages/vegan/index.html)/[website](https://github.com/vegandevs/vegan))
* Tidyverse <sup>*</sup> ([CRAN](https://cran.r-project.org/web/packages/tidyverse/index.html)/[website](https://www.tidyverse.org/)/[paper](https://joss.theoj.org/papers/10.21105/joss.01686))
* PairwiseAdonis <sup>*</sup> ([website](https://github.com/pmartinezarbizu/pairwiseAdonis))

<sup>*</sup> _Indicates that this is an R package._


### Downloading and Configuring RStudio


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

