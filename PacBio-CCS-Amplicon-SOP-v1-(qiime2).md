This standard operating procedure (SOP) is based on [QIIME2][1] and is meant for users who want to quickly run their PacBio CCS amplicon data through the Microbiome Helper virtual box image and for internal use. Note that this workflow simply adapts our current Illumina amplicon workflows by altering the first steps to be compatible with the PacBio datatype, therefore you will need to use and familiarize yourself with the Illumina workflow of your choice on the right menu bar in order to complete processing.

If you use this workflow make sure to keep track of the commands you use locally as this page will be updated over time (see "revisions" above for earlier versions).

## Requirements

This workflow assumes that you have QIIME2 installed in a conda environment (the appropriate version matching the Illumina workflow you will continue) and that you also have the [seqtk][2] toolset installed in this environment.

This workflow also assumes that the input is raw Circular Consensus Sequencing (CCS) PacBio data in demultiplexed FASTQ format located within a folder called `raw_data`. The filenames can be almost anything you wish (contrary to most QIIME2 importing) since you are going to use a "manifest file" to list each file.

## 1. First steps

### Steps 1.1 to 1.4

As per the Illumina amplicon SOP.

### 1.5 Import FASTQs as QIIME 2 artifact

To standardize QIIME 2 analyses and to keep track of provenance (i.e. a list of what commands were previously run to produce a file) a special format is used for all QIIME 2 input and output files called an "artifact" (with the extension QZA). The first step is to import the raw reads as a QZA file.

```
mkdir reads_qza
    
qiime tools import \
   --type SampleData[PairedEndSequencesWithQuality] \
   --input-path raw_data/ \
   --output-path reads_qza/reads.qza \
   --input-format CasavaOneEightSingleLanePerSampleDirFmt
```

All of the FASTQs are now in the single artifact file `reads_qza/reads.qza`. This file format can be a little confusing at first, but it is actually just a zipped folder. You can manipulate and explore these files better with the `qiime tools` utilities (e.g. `peek` and `view`).

### 1.6 Trim primers with cutadapt
Screen out reads that do not begin with primer sequence and remove primer sequence from reads using the [cutadapt][4] QIIME 2 plugin. The below primers correspond to the 16S V6-V8 region (Bacteria-specific primer set).

```
qiime cutadapt trim-paired \
   --i-demultiplexed-sequences reads_qza/reads.qza \
   --p-cores $NCORES \
   --p-front-f ACGCGHNRAACCTTACC \
   --p-front-r ACGGGCRGTGWGTRCAA \
   --p-discard-untrimmed \
   --p-no-indels \
   --o-trimmed-sequences reads_qza/reads_trimmed.qza
```

If you received the error `--p-cores option requires an argument` make sure that you set the `NCORES` bash variable as described above.


If using 16S V4/V5 primers, use these options in the above command: 
```
   --p-front-f GTGYCAGCMGCCGCGGTAA \
   --p-front-r CCGYCAATTYMTTTRAGTTT \
```

If using 16S V6/V8 Archaeal primers, use these options in the above command: 
```
   --p-front-f TYAATYGGANTCAACRCC \
   --p-front-r CRGTGWGTRCAAGGRGCA \
```

If using 18S V4 primers, use these options in the above command: 
```
   --p-front-f CYGCGGTAATTCCAGCTC \
   --p-front-r AYGGTATCTRATCRTCTTYG \
```

If using Fungal ITS2 primers, use these options in the above command: 
```
   --p-front-f GTGAATCATCGAATCTTTGAA \
   --p-front-r TCCTCCGCTTATTGATATGC \
```

### 1.7 Summarize trimmed FASTQs

You can run the `demux summarize` command after trimming the reads to get a report of the number of reads per sample and quality distribution across the reads. This generates a more basic output compared to FASTQC/MultiQC, but is sufficient for this step.

```
qiime demux summarize \
   --i-data reads_qza/reads_trimmed.qza \
   --o-visualization reads_qza/reads_trimmed_summary.qzv
```

Note that we gave the output file above the extension `.qzv` since this a special type of artifact file - a **visualization**. You can look at the visualization by uploading the file to the [QIIME2 view website][3] and clicking on the `Interactive Quality Plot` tab at the top of the page

## 2. Denoising the reads into amplicon sequence variants

At this stage the main 2 pipelines you can use are based on either [deblur][5] or [DADA2][6]. Below we will describe the commands for running deblur. See [here][17] if you are interested in running DADA2. 

### 2.1 Join paired-end reads
Currently deblur doesn't support unjoined paired-end reads. Forward and reverse reads can be joined with [VSEARCH][7] as shown below. Note that this command is more stringent than other approaches like [PEAR][28] when joining reads. If a low proportion of reads are joined at this step then one solution would be to export the data from QIIME2, run PEAR (see the `run_pear.pl` script that is part of this repository), and then re-import your data.

```
qiime vsearch join-pairs \
   --i-demultiplexed-seqs reads_qza/reads_trimmed.qza \
   --o-joined-sequences reads_qza/reads_trimmed_joined.qza
```

### 2.2 Filter out low-quality reads

This command will filter out low-quality reads based on the default options.

```
qiime quality-filter q-score-joined \
   --i-demux reads_qza/reads_trimmed_joined.qza \
   --o-filter-stats filt_stats.qza \
   --o-filtered-sequences reads_qza/reads_trimmed_joined_filt.qza
```

It is a good idea at this point just to verify that there haven't been any substantial losses of reads, before going through the whole ASV process, at either the joining or quality-filtering steps above:

```
qiime demux summarize \
   --i-data reads_qza/reads_trimmed_joined_filt.qza \
   --o-visualization reads_qza/reads_trimmed_joined_filt_summary.qzv
```

### 2.3 Running deblur

Run the [deblur][5] workflow to correct reads and get amplicon sequence variants (ASVs). Note that the below command will retain singletons, which would have been filtered out unless we set ```--p-min-reads 1```, and is for 16S sequences only. For other amplicon regions, you can either use the ```denoise-other``` option in the command and specify a reference database of sequences to use for positive filtering (as in the below versions for 18S and ITS) or use DADA2 as described below (the former still being preferred due to speed considerations).

Note that you will need to trim all sequences to the same length with the ```--p-trim-length``` option if you get an error. In order to determine the correct length to trim down to, take a look at the summary visualization generated above in order to select a length to trim back to that maintains the largest/acceptable quantity of reads. Finally, input that length in the deblur option ```--p-trim-length``` below and rerun the command.

```
qiime deblur denoise-16S \
   --i-demultiplexed-seqs reads_qza/reads_trimmed_joined_filt.qza \
   --p-trim-length -1 \
   --p-sample-stats \
   --p-jobs-to-start $NCORES \
   --p-min-reads 1 \
   --output-dir deblur_output
```

When running 18S and ITS data with deblur you will need to specify custom reference files, which can be downloaded [here][21].

For the **18S version** (note the first command imports the deblur database and only needs to be run once on your system):

```
qiime tools import \
   --input-path /home/shared/rRNA_db/gb203_pr2_all_10_28_99p_clean_prob-rm.fasta \
   --output-path /home/shared/rRNA_db/gb203_pr2_all_10_28_99p_clean_prob-rm.qza \
   --type 'FeatureData[Sequence]'

qiime deblur denoise-other \
   --i-demultiplexed-seqs reads_qza/reads_trimmed_joined_filt.qza \
   --i-reference-seqs /home/shared/rRNA_db/gb203_pr2_all_10_28_99p_clean_prob-rm.qza \
   --p-trim-length -1 \
   --p-sample-stats \
   --p-jobs-to-start $NCORES \
   --p-min-reads 1 \
   --output-dir deblur_output
```

For the **ITS version** (note the first command imports the deblur database and only needs to be run once on your system):

```
qiime tools import \
   --input-path /home/shared/rRNA_db/UNITE_sh_refs_qiime_ver8_99_s_all_02.02.2019.fasta \
   --output-path /home/shared/rRNA_db/UNITE_sh_refs_qiime_ver8_99_s_all_02.02.2019.qza \
   --type 'FeatureData[Sequence]'

qiime deblur denoise-other \
   --i-demultiplexed-seqs reads_qza/reads_trimmed_joined_filt.qza \
   --i-reference-seqs /home/shared/rRNA_db/UNITE_sh_refs_qiime_ver8_99_s_all_02.02.2019.qza \
   --p-trim-length -1 \
   --p-sample-stats \
   --p-jobs-to-start $NCORES \
   --p-min-reads 1 \
   --output-dir deblur_output
```

### 2.4 Summarizing deblur output

Once a denoising pipeline has been run you can summarize the output table with the below command, which will create a visualization artifact for you to view.

```
qiime feature-table summarize \
   --i-table deblur_output/table.qza \
   --o-visualization deblur_output/deblur_table_summary.qzv
```

We will use this visualization later to determine the the cut-offs for filtering the table below, but for now you should mainly take a look at the visualization to **ensure that sufficient reads have been retained after running deblur**. This denoising tool filters out reads that either do match to known noise or that do not match with low similarity to the expected amplicon region. If your samples have very low depth after running deblur (compared to the input read depth) this could be a red flag that either you ran the tool incorrectly, you have a lot of noise in your data, or that deblur is inappropriate for your dataset.

## 3. Assign taxonomy to ASVs

[1]: https://docs.qiime2.org/2020.2/
[2]: https://github.com/lh3/seqtk

[3]: https://view.qiime2.org/
[4]: http://cutadapt.readthedocs.io/en/stable/guide.html
[5]: https://github.com/biocore/deblur
[6]: https://benjjneb.github.io/dada2/tutorial.html
[7]: https://github.com/torognes/vsearch
[8]: https://github.com/qiime2/q2-fragment-insertion
[9]: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5904434/
[10]: http://scikit-learn.org/stable/
[11]: https://www.arb-silva.de/
[12]: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4450248/
[13]: http://kiwi.cs.dal.ca/Software/STAMP
[14]: https://docs.qiime2.org/2020.2/tutorials/filtering/
[15]: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
[16]: https://multiqc.info/
[17]: https://github.com/LangilleLab/microbiome_helper/wiki/QIIME2-DADA2-Quick-Reference
[18]: http://kronos.pharmacology.dal.ca/public_files/taxa_classifiers/qiime2-2020.2_classifiers
[20]: https://github.com/LangilleLab/microbiome_helper/wiki/STAMP-preparation
[21]: http://kronos.pharmacology.dal.ca/public_files/deblur_ref/
[22]: https://github.com/LangilleLab/microbiome_helper/wiki/QIIME-2-de-novo-tree-creation
[23]: https://github.com/picrust/picrust2/wiki
[24]: https://github.com/LangilleLab/microbiome_helper/wiki/Random-Forest-Tutorial
[25]: https://bioconductor.org/packages/release/bioc/html/ALDEx2.html
[26]: https://github.com/bryandmartin/corncob
[27]: https://docs.qiime2.org/2020.2/data-resources/
[28]: https://cme.h-its.org/exelixis/web/software/pear/
[29]: https://library.qiime2.org/plugins/q2-fragment-insertion/16/