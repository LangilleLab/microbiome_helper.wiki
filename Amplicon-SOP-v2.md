_Last updated: 21 June 2018_ 

**This workflow is based on the [QIIME2 tutorials](https://docs.qiime2.org/2018.2/tutorials/)** and is meant for users who want to quickly run their amplicon data through the Microbiome Helper virtual box and for internal use. **There are more detailed descriptions and tutorials on the QIIME2 website**, which we recommend you check out!

Be sure to keep track of the commands you use locally, as this SOP is continually updated (see "revisions" above for earlier versions).

*This workflow starts with raw paired-end MiSeq data in demultiplexed FASTQ format assumed to be located within a folder called `raw_data`*. This workflow will assume that 4 CPUs are available.

1. You should run this workflow in a conda environment, which makes sure the correct version of the Python packages required by QIIME2 are being used. You can activate this conda environment with this command:
    ```
    source activate qiime2-2017.12
    ```

2. Run FastQC to allow manual inspection of the quality of sequences.
    ```
    mkdir fastqc_out
    fastqc -t 4 raw_data/* -o fastqc_out/
    ```

3. Screen out reads that do not being with primer sequence and remove primer sequence from reads. Note this command uses [GNU parallel](https://www.gnu.org/software/parallel/), you check out our tutorial [here](https://github.com/LangilleLab/microbiome_helper/wiki/Quick-Introduction-to-GNU-Parallel). The below primers correspond to the V6-V8 region.
    ```
    mkdir primer_trimmed_fastqs

    parallel --link --jobs 4 \
      'cutadapt \
        --pair-filter any \
        --no-indels \
        --discard-untrimmed \
        -g ACGCGHNRAACCTTACC \
        -G ACGGGCRGTGWGTRCAA \
        -o primer_trimmed_fastqs/{1/}.gz \
        -p primer_trimmed_fastqs/{2/}.gz \
        {1} {2} \
        > primer_trimmed_fastqs/{1/}_cutadapt_log.txt' \
      ::: fastq/*_R1_*.fastq.gz ::: fastq/*_R2_*.fastq.gz
    ```

4. Filter out low-quality reads with [DADA2](https://benjjneb.github.io/dada2/index.html). You can see all the options for this Rscript by typing ```dada2_filter.R -h```. You will likely need to change the ```--truncLen``` (lengths to truncate forward and reverse reads), ```--maxEE``` (max number of expected errors permitted in forward and reverse), ```--f_match``` (regex that matches forward FASTQs only), and ```--r_match``` (regex that matches reverse FASTQs only) options.
    ```
    dada2_filter.R \
            -f primer_trimmed_fastqs --truncLen 270,210 --maxN 0 \
            --maxEE 1,2 --truncQ 2 --threads 4 --f_match _R1_.*fastq.gz \
            --r_match _R2_.*fastq.gz
    ```

5. Import filtered FASTQs into QIIME2 as artifact.
    ```
    qiime tools import \
          --type SampleData[JoinedSequencesWithQuality] \
          --input-path filtered_fastqs \
          --output-path filtered_fastqs.qza \
          --source-format CasavaOneEightSingleLanePerSampleDirFmt
    ```

6. Stitch reads with [VSEARCH](https://github.com/torognes/vsearch):
    ```
    qiime vsearch join-pairs \
          --i-demultiplexed-seqs filtered_fastqs_renamed.qza \
          --o-joined-sequences filtered_fastqs_renamed_joined.qza
    ```

7. Run [deblur](https://github.com/biocore/deblur) to correct reads and get amplicon sequence variants (ASVs).
    ```
    qiime deblur denoise-16S \
          --i-demultiplexed-seqs filtered_fastqs.qza \
          --p-trim-length -1 \
          --p-sample-stats \
          --p-jobs-to-start 4 \
          --output-dir deblur_output
    ```

8. Filter rare ASVs from table that are not called by at least 10 reads (this choice will change depending on your own data).
    ```
    qiime feature-table filter-features \
          --i-table deblur_output/table.qza \
          --p-min-frequency 10 \
          --p-min-samples 1 \
          --o-filtered-table deblur_output/table_filt.qza
    ```

9. Filter seqs from sequence object that aren't found in filtered table.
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