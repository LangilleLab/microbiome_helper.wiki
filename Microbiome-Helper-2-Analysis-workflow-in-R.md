**Authors:** Robyn Wright<br>
**Modifications by:** NA <br>
**Based on initial versions by:** Robyn Wright and Ben Fisher for previous workshops

> **Please note: We think that everything here should work, but we are still testing/developing this so use with caution :)**

## Introduction

Here we are aiming to give some examples for a typical analysis workflow that we would carry out. Often, members of the Langille lab will use several different methods for analysing and plotting data, so this is not completely comprehensive, but should offer some examples of the types of analyses that can be performed and is hopefully a good starting point for many people. 

The initial importing steps may differ depending on what kind of data you are looking at, but many of the analyses will be similar regardless. 

## Getting started in RStudio

You can choose to run RStudio locally on your own computer, or on something like RStudio server. If you are using an AWS server then this is already installed, and it is already installed on many servers. 

If you are using an AWS server then you will need to set a password: `sudo passwd ubuntu` - enter your new password when prompted.
You can then go to http://##.##.###.##:8080/ - you'll need to switch out the # for your public IPv4 address.


## Importing data

### Marker gene

## Stacked bar plots

## Heatmaps

## Phylogenetic trees

## Alpha/beta diversity

### Ordination

### Heatmap/dendrogram

## Differential abundance 

### ANCOM

### ALDEx

### MaAsLin

### radEmu

## Output R Notebook

## Other things to be added at a later date

* Metagenomics taxonomic data
* Functional data (PICRUSt2 predictions or metagenomic annotations)
* Stratified data
* Fundamentals of adding plots together (e.g. ordering by taxa so that a heatmap will appear in the same order as the tree and can be linked?)
* Taxonomic contributions to function of interest
* Longitudinal analysis
* Combining taxonomic/functional visualisations with JarrVis