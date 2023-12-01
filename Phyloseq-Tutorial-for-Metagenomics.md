**Author:** [Ben Fisher](mailto:benfisher@dal.ca)


## Table of Contents

* [Introduction](#introduction)
* [Setup](#setup)
  - _[Downloading and Configuring RStudio](#downloading-and-configuring-rstudio)_
  - _[Setting up your conda environment](#setting-up-your-conda-environment)_

* [Preparing data for Phyloseq with `kraken-biom`](#preparing-data-for-Phyloseq-with-kraken-biom)
* [Importing and formatting Phyloseq data](#importing-and-formatting-phyloseq-data)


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
* BiocManager <sup>*</sup> ([CRAN](https://cloud.r-project.org/web/packages/BiocManager/index.html)/[website](https://github.com/Bioconductor/BiocManager))
* Phyloseq <sup>*</sup> ([Bioconductor](https://bioconductor.org/packages/release/bioc/html/phyloseq.html)/[website](https://joey711.github.io/phyloseq/)/[paper](https://doi.org/10.12688/f1000research.8986.2))
* Vegan <sup>*</sup> ([CRAN](https://cran.r-project.org/web/packages/vegan/index.html)/[website](https://github.com/vegandevs/vegan))
* Tidyverse <sup>*</sup> ([CRAN](https://cran.r-project.org/web/packages/tidyverse/index.html)/[website](https://www.tidyverse.org/)/[paper](https://joss.theoj.org/papers/10.21105/joss.01686))
* PairwiseAdonis <sup>*</sup> ([website](https://github.com/pmartinezarbizu/pairwiseAdonis))

<sup>*</sup> _Indicates that this is an R package._

## Setup
### Downloading and Configuring RStudio

First download the latest version of R for your operating system, then download RStudio. The Instructions to do so are found [here on the Posit website](https://posit.co/download/rstudio-desktop/). If you would like a crash course, check out [this resource](https://www.datacamp.com/tutorial/r-studio-tutorial).

Once you have obtained RStudio, run it and paste the following code into the console:
_Note that installing tidyverse can take some time._
```
install.packages("devtools","BiocManager","vegan","tidyverse")
devtools::install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")
BiocManager::install("phyloseq")
```
Now your R packages are installed! Notice that the last two commands don't use the `install.packages()` function of base R. This is because these specific packages come from different repositories and require additional packages (`devtools`, `BiocManager`) to install - that's why we installed those first.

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

<details>
  <summary><b>If you did not follow the previous tutorial: </b>(<i>click to expand</i>)</summary>
  <!-- have to be followed by an empty line! -->
<br>
<i>If you do not have miniconda installed, you must first so by following the instructions for your operating system <a href="https://docs.conda.io/projects/miniconda/en/latest/">here</a></i><br>

<i>With conda installed, run the following commands:</i>
```
conda config --add channels bioconda
conda config --add channels conda-forge
conda create --name taxonomic
```
<i>Now you can activate the conda environment with:</i>
```
conda activate taxonomic
```
<i>Then, install the packages necessary for this tutorial from the **bioconda** channel.</i>
```
conda install -c bioconda kraken2
conda install -c bioconda bracken
```
</details>


#### Install kraken-biom
We must now add a new package, `kraken-biom` to the `taxonomic` environment. Inside the activated conda environment, install the package with:
```
pip install kraken-biom
```
_(see the_ `kraken-biom` _[GitHub](https://github.com/smdabdoub/kraken-biom#installation) for other installation options)._


## Preparing data for Phyloseq with `kraken-biom`

**If you are using your own data,** you need to have run Kraken2 and Bracken as detailed in our [Metagenomics (taxonomic annotation)](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(taxonomic-annotation;-IMPACTT-2022)#4-generating-taxonomic-profiles-with-kraken2--bracken) tutorial. The output files should be in the `.kreport` format.

`kraken-biom` creates [BIOM-format](https://biom-format.org/) tables from [Kraken](http://ccb.jhu.edu/software/kraken/)/[Bracken](https://ccb.jhu.edu/software/bracken/) output. By default, the Kraken/Bracken `.kreport` file format is not supported by Phyloseq's import functions. `kraken-biom` makes it easy to translate your experiment's data into a format that Phyloseq can readily use.

### Identify which files you will import to Phyloseq
First, navigate to the folder containing the Bracken-corrected `.kreport` files:
```
cd metagenome_tutorial/
cd kraken2_kreport_RefSeqCompleteV205/
```
If you use the `ls` command, you will see that there are 40 files in this folder, which look like:
```
CSM79HR8_0.0_RefSeqCompleteV205_bracken.kreport
CSM79HR8_0.0_RefSeqCompleteV205.kreport
CSM79HR8_0.1_RefSeqCompleteV205_bracken.kreport
CSM79HR8_0.1_RefSeqCompleteV205.kreport
CSM7KOMH_0.0_RefSeqCompleteV205_bracken.kreport
CSM7KOMH_0.0_RefSeqCompleteV205.kreport
CSM7KOMH_0.1_RefSeqCompleteV205_bracken.kreport
CSM7KOMH_0.1_RefSeqCompleteV205.kreport
...
PSM7J18I_0.1_RefSeqCompleteV205.kreport
```
From the previous tutorial, the files are distinguished by two things:
1. The confidence threshold that was used in Kraken
1. The suffix indicating if the `.kreport` was re-estimated with Bracken.

We want to use these two features to properly select our files. We should only use files that are annotated at the same confidence threshold (i.e. 0.1), and that are processed the same (i.e. with Bracken). We **do not** want to mix files with different confidence thresholds or files that have been re-estimated by Bracken with files that have not.

Given these criteria, let's say that our files of interest are:
1. _Files processed in Kraken with a confidence threshold of 0.1_
2. _Files that have been re-estimated by Bracken_

To choose only these files, we can use a **Regular Expression** (sometimes called _regex_). The following regex will match the relevant files based on the filenames; we can test the expression using `ls`:
```
ls *_0.1_*_bracken.kreport
```
which returns a list of 10 files:
```
CSM79HR8_0.1_RefSeqCompleteV205_bracken.kreport
CSM7KOMH_0.1_RefSeqCompleteV205_bracken.kreport
HSM6XRQY_0.1_RefSeqCompleteV205_bracken.kreport
HSM7J4QT_0.1_RefSeqCompleteV205_bracken.kreport
HSMA33J3_0.1_RefSeqCompleteV205_bracken.kreport
HSMA33KE_0.1_RefSeqCompleteV205_bracken.kreport
MSM79HA3_0.1_RefSeqCompleteV205_bracken.kreport
MSM9VZHR_0.1_RefSeqCompleteV205_bracken.kreport
MSMB4LXW_0.1_RefSeqCompleteV205_bracken.kreport
PSM7J18I_0.1_RefSeqCompleteV205_bracken.kreport
```
This regex works by using a combination of `*`, which is a [wildcard](https://tldp.org/LDP/GNU-Linux-Tools-Summary/html/x11655.htm) that matches any number of any character, and the specific strings `_0.1_` and `_bracken.kreport` that are shared only by the files we want. Including the `*` allows there to be different characters in between the ones we want to be constant, so we can successfully match multiple file names with one expression.

### Specifying the input for `kraken-biom`
```
kraken-biom $(ls *_0.1_*_bracken.kreport) -o taxa.biom --fmt json
```
#### A few notes about this command:
* we use the regex discussed in the section above to efficiently pass all of the file names to `kraken-biom`. The `ls` command with the regex is inside parenthesis preceded by a dollar sign `$`. Technically, this means that the command is executed within a _subshell_, and its value, which is our list of 10 files, is returned and used by `kraken-biom`. You can think of it as being similar to the order of operations in mathematics: the subshell(s) will be evaluated first.
* Other subshell commands, such as `cat` with a file containing file names can be used if desired.
* The `-o` flag specifies the output file. This will be written to the current directory, but you could specify an absolute path for the output file. Without the output flag, `kraken-biom` will write a file to the current directory called `table.biom`
* The `--fmt` flag specifies the BIOM format. The program supports 3 output types, but we want to specify `json` as our desired format because it is not the default.
* If we did not use the regex, the equivalent expression would be:
```
kraken-biom CSM79HR8_0.1_RefSeqCompleteV205_bracken.kreport CSM7KOMH_0.1_RefSeqCompleteV205_bracken.kreport HSM6XRQY_0.1_RefSeqCompleteV205_bracken.kreport HSM7J4QT_0.1_RefSeqCompleteV205_bracken.kreport HSMA33J3_0.1_RefSeqCompleteV205_bracken.kreport HSMA33KE_0.1_RefSeqCompleteV205_bracken.kreport MSM79HA3_0.1_RefSeqCompleteV205_bracken.kreport MSM9VZHR_0.1_RefSeqCompleteV205_bracken.kreport MSMB4LXW_0.1_RefSeqCompleteV205_bracken.kreport PSM7J18I_0.1_RefSeqCompleteV205_bracken.kreport -o taxa.biom --fmt json
```
_This hopefully conveys that clever regex's can often make your life easier!_

Congrats! Our data is now ready for Phyloseq. You should have a file called `taxa.biom`. This file is only a single line, so if you check it out with `head` or `cat`, your screen will be covered in one long string.

## Importing and formatting Phyloseq data
### Create the R Project File
In RStudio, create a new project by doing `File > New Project ...`, select `New Directory`, `New Project`, and name your project `"Phyloseq"`. The directory can be stored as a subdirectory in its default location, or wherever you would like to store it. Leave the `"Create a git repository"` _(if visible)_ and `"Use renv with this project"` options **unchecked**.
### Create the R Notebook
Using the menus, click `File > New File > R Notebook`, which will open an Untitled R markdown (Rmd) document. R notebooks are helpful in that you can run several lines, or **_chunks_** of code at the same time, and the results will appear within the document itself _(in the whitespace following the chunk)_.

The default R Notebook contains a header and some information you may find helpful. Try running the chunk containing `plot(cars)` to see what happens!

You do not need to preserve most of the information in the new, untitled document. Select all of its contents by click+dragging your cursor or entering the **`ctrl+a`** shortcut, and press **`backspace`** or **`delete`** to clear the document. Then, copy the following block of code and paste it (**`ctrl+v`**) into the blank notebook:
````
---
title: "Phyloseq Notebook"
output: html_notebook
---

This is an [R Markdown](http://rmarkdown.rstudio.com) Notebook. When you execute code within the notebook, the results appear beneath the code. 

```{r}

```
````
Your document should now look like this. The **chunks** are distinguished by the grey shading. Everything between the first ` ```{r} ` and subsequent` ``` ` belongs to the chunk. Anything written in the white space surrounding the chunk is meant to be annotation. 
![Screenshot 2023-12-01 154040](https://github.com/LangilleLab/microbiome_helper/assets/106988687/41050078-0bfd-4f5d-92e5-2c53f0706c63)

#### Adding new chunks
To add a new chunk into your R notebook, either:
1. Navigate to `Code > Insert Chunk` from the toolbar, or,
2. Use the shortcut **`ctrl+alt+I`**

### Loading your Packages
When you open RStudio, although you have downloaded the packages required for this analysis, they may not be loaded into your environment. To do this, run the following commands:
```
library(tidyverse)
library(phyloseq)
library(vegan)
library(pairwiseAdonis)
```

