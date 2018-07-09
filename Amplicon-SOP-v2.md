### Currently under construction!

_Last updated: 9 July 2018_ 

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

```
qiime dada2 denoise-paired --i-demultiplexed-seqs reads_qza/reads_trimmed.qza \
                           --p-trunc-len-f 270 \
                           --p-trunc-len-r 210 \
                           --p-max-ee 2 \
                           --p-n-threads 4 \
                           --output-dir dada2_output
```

9. Filter rare ASVs from table that are not called by at least 10 reads (this choice will change depending on your own data).
    ```
    qiime feature-table filter-features \
          --i-table deblur_output/table.qza \
          --p-min-frequency 10 \
          --p-min-samples 1 \
          --o-filtered-table deblur_output/table_filt.qza
    ```

10. Filter seqs from sequence object that aren't found in filtered table.
```
qiime feature-table filter-seqs \
--i-data deblur_output/representative_sequences.qza \
--i-table deblur_output/table_filt.qza \
--o-filtered-data deblur_output/rep_seqs_filt.qza
```

The above filtered count and sequence objects can be used with additional QIIME2 tools to generate [diversity metrics](https://docs.qiime2.org/2018.2/tutorials/moving-pictures/#generate-a-tree-for-phylogenetic-diversity-analyses) or determine the [taxonomic composition](https://docs.qiime2.org/2018.2/tutorials/moving-pictures/#taxonomic-analysis) of your samples.

QIIME2 also provides two tools for testing for differential abundance between your samples: [gneiss](https://docs.qiime2.org/2018.2/tutorials/gneiss/) and [ANCOM](https://docs.qiime2.org/2018.2/tutorials/moving-pictures/#differential-abundance-testing-with-ancom)

To use these files with other tools you can export the final objects as BIOM and FASTA (and rename them).

```
qiime tools export deblur_output/table_filt_rare.qza --output-dir deblur_output_final
qiime tools export deblur_output/rep_seqs_filt_rare.qza --output-dir deblur_output_final

mv deblur_output_final/feature-table.biom deblur_output_final/hmp2_ibd_16S.biom
mv deblur_output_final/dna-sequences.fasta deblur_output_final/hmp2_ibd_16S_rep_seqs.fasta
```