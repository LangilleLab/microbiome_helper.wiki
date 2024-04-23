This tutorial is for the [2024 CBW bioinformatics workshop](https://github.com/LangilleLab/microbiome_helper/wiki/CBW-workshop-2024-beginner) running from May 27th-30th. It is based on the Amplicon SOP v2 available on the [Microbiome Helper repository](https://github.com/LangilleLab/microbiome_helper/wiki/Amplicon-SOP-v2-(qiime2-2022.11)) and previous workshops designed by Diana Haider and Robert Beiko.

**Authors:** Monica Alvaro Fuss

## Table of Contents

1. [Build tree](https://github.com/LangilleLab/microbiome_helper/wiki/Microbial-diversity-metrics-and-data-visualization-with-QIIME2#1-build-tree-withsepp-qiime-2-plugin)

2. [Generate rarefaction curves](https://github.com/LangilleLab/microbiome_helper/wiki/Microbial-diversity-metrics-and-data-visualization-with-QIIME2#2-generate-rarefaction-curves)

3. [Calculating diversity metrics and generating ordination plots](https://github.com/LangilleLab/microbiome_helper/wiki/Microbial-diversity-metrics-and-data-visualization-with-QIIME2#3-calculating-diversity-metrics-and-generating-ordination-plots)

4. [Generate stacked bar chart of taxa relative abundances](https://github.com/LangilleLab/microbiome_helper/wiki/Microbial-diversity-metrics-and-data-visualization-with-QIIME2#4-generate-stacked-bar-chart-of-taxa-relative-abundances)

5. [Identifying differentially abundant features with ANCOM](https://github.com/LangilleLab/microbiome_helper/wiki/Microbial-diversity-metrics-and-data-visualization-with-QIIME2#5-identifying-differentially-abundant-features-with-ancom)

6. [Exporting the final abundance, profile and sequence files](https://github.com/LangilleLab/microbiome_helper/wiki/Microbial-diversity-metrics-and-data-visualization-with-QIIME2#6-exporting-the-final-abundance-profile-and-sequence-files)

## Introduction

This tutorial provides a walkthrough of an end-to-end pipeline using the command line interface for the analysis of high-throughput marker gene data. Commonly used marker genes for microbiome analysis include the 16S ribosomal RNA (rRNA) for prokaryotes, 18S rRNA for eukaryotes, and the internal transcribed spacer (ITS) for fungi. In this tutorial, we will explore a 16S rRNA dataset from wild blueberry (*Vaccinium angustifolium*) soil communities from both bulk and rhizosphere soils associated with either natural or managed habitats. You can read more about the study in these papers:

- [Variation in Bacterial and Eukaryotic Communities Associated with Natural and Managed Wild Blueberry Habitats](https://apsjournals.apsnet.org/doi/10.1094/PBIOMES-03-17-0012-R)
- [Metagenomic Functional Shifts to Plant Induced Environmental Changes](https://www.frontiersin.org/articles/10.3389/fmicb.2019.01682/full#B50)

In [Module 2](https://github.com/LangilleLab/microbiome_helper/wiki/CBW-2024-Beginner-Module-2:-Marker-gene-profiling) we covered the basics of marker gene analysis from raw reads to filtered feature table, and in Module 3 we will explore examples of downstream analyses that can be used to draw biological conclusions from these data. The pipeline described is embedded in the latest version of QIIME2 (Quantitative Insights into Microbial Ecology version 2023.2), which is a popular microbiome bioinformatics platform for microbial ecology built on user-made software packages called plugins that work on QIIME2 artifact or QZA files. Documentation for these plugins can be found in the [QIIME 2 user documentation](https://docs.qiime2.org/2023.2/), along with tutorials and other useful information. QIIME2 also provides interpretable visualizations that can be accessed by opening any generated QZV files within [QIIME2 View](https://view.qiime2.org/).

```
mkdir bmb_module3
cd bmb_module3
```

```
conda activate qiime2-2024.2
```

```
conda activate qiime2-backup
```

When you are finished this tutorial you can deactivate the conda environment using:

```
conda deactivate
```

#### Practical considerations

- If you run into problems copying the commands directly, try copying each line individually or typing them manually into the terminal. 

- Visualizing your data is always a good idea at any time during an analysis. In the interest of time, you will only be required to do so when you need to retrieve specific information from the visualization, but we have added some optional steps for you to explore if you wish.

- Due to the time and memory constraints of this workshop, we will provide some of the necessary output files.