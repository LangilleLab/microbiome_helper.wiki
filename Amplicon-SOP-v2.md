### Currently under construction!

_Last updated: 10 July 2018_ 

**This workflow is based on the [QIIME2 tutorials](https://docs.qiime2.org/2018.2/tutorials/)** and is meant for users who want to quickly run their amplicon data through the Microbiome Helper virtual box and for internal use. **There are more detailed descriptions and tutorials on the QIIME2 website, which we recommend you check out!**

If you use this workflow make sure to keep track of the commands you use locally as this page will be updated over time (see "revisions" above for earlier versions).

This workflow assumes that 4 CPUs are available. Also, it's assumed that the input is raw paired-end MiSeq data in demultiplexed FASTQ format located within a folder called `raw_data`. The filenames are expected to look like this: `105CHE6WT_S325_L001_R1_001.fastq.gz`, where each field separated by an `_` character corresponds to: (1) the sample id, (2) the barcode id, (3) the lane number, (4) the read number (R1 = forward, R2 = reverse), and (5) the set number. You may need to re-name your files to match this format; however, QIIME2 accepts many different input formats so the format and naming scheme you're using may also be supported.

## First steps

### Format metadata file
You can format the metadata file (which is in a compatible format to the QIIME1 mapping files) in a spreadsheet and validate the format using a google spreadsheet plugin as described [on the QIIME2 website](https://docs.qiime2.org/2018.4/tutorials/metadata/#metadata-formatting-requirements). The only required column is the sample id column, which should be first. All other columns should correspond to sample metadata.

### Activate conda environment
You should run this workflow in a conda environment, which makes sure the correct version of the Python packages required by QIIME2 are being used. You can activate this conda environment with this command:
  
```
source activate qiime2-2018.4
```

### Inspect read quality
Run FastQC to allow manual inspection of sequence quality. This is important as a sanity check that your reads are of reasonable quality and to determine how your reads should be trimmed in downstream steps. In particular, you'll want to determine at what length the reads can be trimmed so that low quality bases near the end of the reads are discarded while sufficient reads remain overlapping between the forward and reverse reads. You can run FastQC with this command:

```
mkdir fastqc_out
fastqc -t 4 raw_data/* -o fastqc_out/
```

### Import raw FASTQs as QIIME2 artifact
To keep the directory clean you can put the artifact files in a new directory 

```
mkdir reads_qza
    
qiime tools import --type SampleData[PairedEndSequencesWithQuality] \
                   --input-path raw_data \
                   --output-path reads_qza/reads.qza \
                   --source-format CasavaOneEightSingleLanePerSampleDirFmt
```

### Trim primers with cutadapt
Screen out reads that do not begin with primer sequence and remove primer sequence from reads using [cutadapt](http://cutadapt.readthedocs.io/en/stable/guide.html). The below primers correspond to the V6-V8 region.

```
qiime cutadapt trim-paired --i-demultiplexed-sequences reads_qza/reads.qza \
                           --p-cores 4 \
                           --p-front-f ^ACGCGHNRAACCTTACC \
                           --p-front-r ^ACGGGCRGTGWGTRCAA \
                           --o-trimmed-sequences reads_qza/reads_trimmed.qza
```

At this stage the main 2 pipelines you can use are based on either [deblur](https://github.com/biocore/deblur) or [DADA2](https://benjjneb.github.io/dada2/tutorial.html).

## Prepping and running deblur workflow (Option 1):

### Join paired-end reads
Currently deblur doesn't support unjoined paired-end reads. Forward and reverse reads can be joined with [VSEARCH](https://github.com/torognes/vsearch):

```
qiime vsearch join-pairs --i-demultiplexed-seqs reads_qza/reads_trimmed.qza \
                         --o-joined-sequences reads_qza/reads_trimmed_joined.qza
```

### Filter out low-quality reads.

This command will filter out low-quality reads based on the default options.

```
qiime quality-filter q-score-joined --i-demux reads_qza/reads_trimmed_joined.qza \
                                    --o-filter-stats filt_stats.qza \
                                    --o-filtered-sequences reads_qza/reads_trimmed_joined_filt.qza
```

### Running deblur

Run the [deblur](https://github.com/biocore/deblur) workflow to correct reads and get amplicon sequence variants (ASVs). Note that you will need to trim all sequences to the same length with the ```--p-trim-length``` option if you get an error. Also note that the below command will retain singletons, which would have been filtered out unless we set ```--p-min-reads 1```.

```
qiime deblur denoise-16S --i-demultiplexed-seqs trimmed_filt_joined_reads.qza \
                         --p-trim-length -1 \
                         --p-sample-stats \
                         --p-jobs-to-start 4 \
                         --p-min-reads 1 \
                         --output-dir deblur_output
```

## Running DADA2 workflow (Option 2):

Running the DADA2 pipeline is more straight-forward than the above, but is slower.

### Running DADA2

```
qiime dada2 denoise-paired --i-demultiplexed-seqs reads_qza/reads_trimmed.qza \
                           --p-trunc-len-f 270 \
                           --p-trunc-len-r 210 \
                           --p-max-ee 3 \
                           --p-n-threads 4 \
                           --output-dir dada2_output
```

### Convert stats QZA to TSV

You should take a look at the read count table to see how many reads were retained at each step of the DADA2 pipeline:

```
qiime tools export dada2_output/denoising_stats.qza --output-dir dada2_output
``` 

## Filtering resultant table

### Summarize output table

Once a denoising pipeline has been run you can summarize the output table with the below command, which will create a visualization artifact for your to view. You should use this visualization to decide how to filter your table and also if you want to perform rarefaction on your data (which simplifies your analyses, but throws out data!) you can choose a cut-off based on this file.

```
qiime feature-table summarize --i-table deblur_output/table.qza --output-dir deblur_output/table_summary
```

### Filter out rare ASVs

Based on the above summary visualization you can choose a cut-off for how frequent a variant needs to be (and optionally how many samples need to have the variant) for it to be retained. One possible choice would be to remove all ASVs that have a frequency of less than 0.1% of the mean sample depth. This cut-off excludes ASVs that are likely due to MiSeq bleed-through between runs (reported by Illumina to be 0.1% of reads). To calculate this cut-off you would identify the mean sample depth in the above visualization, multiply it by 0.001, and round to the nearest integer.

Once you've determined how you would like to filter your table you can do so with this command (X is a placeholder for your choice):

```
qiime feature-table filter-features --i-table deblur_output/table.qza \
                                    --p-min-frequency X \
                                    --p-min-samples 1 \
                                    --o-filtered-table deblur_output/table_filt.qza
```

Since the ASVs will be in a separate FASTA file you can exclude the low frequency ASVs from the sequence file with this command:

```
qiime feature-table filter-seqs --i-data deblur_output/representative_sequences.qza \
                                --i-table deblur_output/table_filt.qza \
                                --o-filtered-data deblur_output/rep_seqs_filt.qza
```

## Build quick phylogeny with [FastTree](http://www.microbesonline.org/fasttree/)

### Making multiple-sequence alignment

We'll need to make a multiple-sequence alignment of the ASVs before running FastTree. First, we'll make a folder for the output files.

```
mkdir tree_out
```

We'll use [MAFFT](https://mafft.cbrc.jp/alignment/software/) to make a _de novo_ multiple-sequence alignment of the ASVs.

```
qiime alignment mafft --i-sequences deblur_output/rep_seqs_filt.qza \
                      --p-n-threads 4 \
                      --o-alignment tree_out/rep_seqs_filt_aligned.qza
```

### Filtering multiple-sequence alignment

Variable positions in the alignment need to be masked before FastTree is run, which can be done with this command:

```
qiime alignment mask --i-alignment tree_out/rep_seqs_filt_aligned.qza \
  --o-masked-alignment tree_out/rep_seqs_filt_aligned_masked.qza
```

### Running FastTree

Finally FastTree can be run on this masked multiple-sequence alignment:

```
qiime phylogeny fasttree --i-alignment tree_out/rep_seqs_filt_aligned_masked.qza \
                         --p-n-threads 4 \
                         --o-tree tree_out/rep_seqs_filt_aligned_masked.tre
```

## Generate rarefaction curves

A key quality control step is to plot rarefaction curves for all of your samples to determine if you performed sufficient sequencing. 

```
qiime diversity alpha-rarefaction --i-table
```

## Assign taxonomy

You can assign taxonomy to your ASVs using a Naive-Bayes approach implemented in the [scikit learn](http://scikit-learn.org/stable/) Python library and the [SILVA](https://www.arb-silva.de/) database. Note that we have trained classifiers for a few different amplicon regions already, but you will need to generate your own if your region of interest isn't there.

```
qiime feature-classifier classify-sklearn --i-reads deblur_output/rep_seqs_filt.qza \
                                          --i-classifier /home/shared/taxa_classifiers/classifier_silva_132_99_16S_V6.V8_B969F_BA1406R.qza \
                                          --p-n-jobs 4 \
                                          --output-dir taxa  
```

As with all QZA files, you can export the output file to take a look at the classifications and confidence scores:

```
qiime tools export taxa/classification.qza --output-dir taxa
```

A more useful output is the interactive stacked bar-charts of the taxonomic abundances across samples, which can be output with this command:
```
qiime taxa barplot --i-table deblur_output/table_filt.qza \
                   --i-taxonomy taxa/classification.qza \
                   --m-metadata-file METADATA_FILE \
                   --o-visualization taxa/taxa_barplot.qzv
```



The above filtered count and sequence objects can be used with additional QIIME2 tools to generate [diversity metrics](https://docs.qiime2.org/2018.2/tutorials/moving-pictures/#generate-a-tree-for-phylogenetic-diversity-analyses) or determine the [taxonomic composition](https://docs.qiime2.org/2018.2/tutorials/moving-pictures/#taxonomic-analysis) of your samples.

QIIME2 also provides two tools for testing for differential abundance between your samples: [gneiss](https://docs.qiime2.org/2018.2/tutorials/gneiss/) and [ANCOM](https://docs.qiime2.org/2018.2/tutorials/moving-pictures/#differential-abundance-testing-with-ancom)

To use these files with other tools you can export the final objects as BIOM and FASTA (and rename them).

`
qiime tools export deblur_output/table_filt_rare.qza --output-dir deblur_output_final
qiime tools export deblur_output/rep_seqs_filt_rare.qza --output-dir deblur_output_final

mv deblur_output_final/feature-table.biom deblur_output_final/hmp2_ibd_16S.biom
mv deblur_output_final/dna-sequences.fasta deblur_output_final/hmp2_ibd_16S_rep_seqs.fasta
`