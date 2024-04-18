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

## 1. First steps

### 1.1. Inspect raw data

First, let's take a look at the directory containing our raw reads as well as our metadata file. 

```
ls raw_data
```
```
head Blueberry_metadata_reduced.tsv
```

**Question 1: How many samples are there?**

**Question 2: Into what group(s) are the samples classified?**

### 1.2. Inspect raw read quality

This can be important as a sanity check and to identify outlier samples with particularly low quality, read sizes, read depth, and other metrics. When dealing with raw reads the easiest method to use is a combination of [FASTQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) and [MultiQC](https://multiqc.info/), which you installed and used 

### 1.3. Import FASTQs as QIIME2 artifact

To standardize QIIME 2 analyses and to keep track of provenance (i.e. a list of what commands were previously run to produce a file) a special format is used for all QIIME 2 input and output files called an "artifact" (with the extension QZA). The first step is to import the raw reads as a QZA file. We will first create a new directory.

```
mkdir reads_qza
```

```
qiime tools import --type SampleData[PairedEndSequencesWithQuality] --input-path raw_data/ --output-path reads_qza/reads.qza --input-format CasavaOneEightSingleLanePerSampleDirFmt
```

All of the FASTQs are now in the single artifact file reads_qza/reads.qza. This file format can be a little confusing at first, but it is actually just a zipped folder. You can manipulate and explore these files better with the `qiime tools utilities` (e.g. `peek` and `view`).

### 1.4. Trim primers with cutadapt

Screen out reads that do not begin with primer sequence and remove primer sequence from reads using the [cutadapt](http://cutadapt.readthedocs.io/en/stable/guide.html) QIIME 2 plugin. The below primers correspond to the 16S V6-V8 region (Bacteria-specific primer set).

```
qiime cutadapt trim-paired --i-demultiplexed-sequences reads_qza/reads.qza --p-cores 4 --p-front-f ACGCGHNRAACCTTACC --p-front-r ACGGGCRGTGWGTRCAA --p-discard-untrimmed --p-no-indels --o-trimmed-sequences reads_qza/reads_trimmed.qza
```

Visualizing your output data is a good idea after any step to make sure nothing unexpected occurred. The following command generates a "visualization" file with the extension QZV. 

We still have a few preprocessing requirements to check off our list before denoising, so we can wait until these steps are complete to visualize our data. However, if you would like to see what paired-end reads look like before joining, run the following command and open the QZV file in [QIIME2 View](https://view.qiime2.org/):

```
qiime demux summarize --i-data reads_qza/reads_trimmed.qza --o-visualization reads_qza/reads_trimmed_summary.qzv
```
**Question 3: What would happen if you ran this exact command on V4/V5-amplified sequences?**

## 2. Denoising the reads into amplicon sequence variants

Different denoising tools require different levels of preprocessing before the actual denoising happens. For example, DADA2 performs read joining and quality filtering as part of the denoising step itself, and can be run directly after trimming the primers. Due to speed considerations, we'll be using Deblur instead, which requires that these steps be carried out separately. Guidelines for running DADA2 can be found [here](https://github.com/LangilleLab/microbiome_helper/wiki/QIIME2-DADA2-Quick-Reference). 

### 2.1. Join paired-end reads

Forward and reverse reads can be joined with [VSEARCH](https://github.com/torognes/vsearch) as shown below. This will generate QZA files for both the joined/merged sequences and unmerged sequences.

```
qiime vsearch merge-pairs --i-demultiplexed-seqs reads_qza/reads_trimmed.qza --output-dir reads_qza/reads_joined
```

### 2.2. Filter out low-quality reads

This command will filter out low-quality reads based on the default options.

```
qiime quality-filter q-score --i-demux reads_qza/reads_joined/reads_trimmed_joined.qza --o-filter-stats filt_stats.qza --o-filtered-sequences reads_qza/reads_trimmed_joined_filt.qza
```
