This tutorial is for the [2024 CBW bioinformatics workshop](https://github.com/LangilleLab/microbiome_helper/wiki/CBW-workshop-2024-beginner) running from May 27th-30th. It is based on the Amplicon SOP v2 available on the [Microbiome Helper repository](https://github.com/LangilleLab/microbiome_helper/wiki/Amplicon-SOP-v2-(qiime2-2022.11)) and previous workshops designed by Diana Haider and Robert Beiko.

**Authors:** Monica Alvaro Fuss and Morgan Langille

1. [First steps](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-analysis-using-QIIME2-with-16S-data#1-first-steps)

2. [Denoising reads into amplicon sequence variants](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-analysis-using-QIIME2-with-16S-data#2-denoising-the-reads-into-amplicon-sequence-variants)

3. [Assign taxonomy to ASVs](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-analysis-using-QIIME2-with-16S-data#3-assign-taxonomy-to-asvs)

4. [Filtering resultant table](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-analysis-using-QIIME2-with-16S-data#4-filtering-resultant-table)

## Introduction

This tutorial provides a walkthrough of an end-to-end pipeline using the command line interface for the analysis of high-throughput marker gene data. Commonly used marker genes for microbiome analysis include the 16S ribosomal RNA (rRNA) for prokaryotes, 18S rRNA for eukaryotes, and the internal transcribed spacer (ITS) for fungi. In this tutorial, we will explore a 16S rRNA dataset from wild blueberry (*Vaccinium angustifolium*) soil communities from both bulk and rhizosphere soils associated with either natural or managed habitats. You can read more about the study in these papers:

- [Variation in Bacterial and Eukaryotic Communities Associated with Natural and Managed Wild Blueberry Habitats](https://apsjournals.apsnet.org/doi/10.1094/PBIOMES-03-17-0012-R)
- [Metagenomic Functional Shifts to Plant Induced Environmental Changes](https://www.frontiersin.org/articles/10.3389/fmicb.2019.01682/full#B50)

In module 2 we will cover the basics of marker gene analysis from raw reads to filtered feature table. The pipeline described is embedded in the latest version of QIIME2 (Quantitative Insights into Microbial Ecology version 2024.2), which is a popular microbiome bioinformatics platform for microbial ecology built on user-made software packages called plugins that work on QIIME2 artifact or QZA files. You will have installed the latest version of QIIME2 in [Module 1](https://github.com/LangilleLab/microbiome_helper/wiki/CBW-2024-Module-1:-Introduction-to-sequencing-data-analysis), so you can either activate that environment with the commands below or activate our backup QIIME2 environment if you ran into any problems with the installation. Documentation for these plugins can be found in the [QIIME 2 user documentation](https://docs.qiime2.org/2023.2/), along with tutorials and other useful information. QIIME2 also provides interpretable visualizations that can be accessed by opening any generated QZV files within [QIIME2 View](https://view.qiime2.org/).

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

