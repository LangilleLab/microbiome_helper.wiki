This tutorial is for the [2022 IMPACTT bioinformatics workshop](https://www.impactt-microbiome.ca/bioinformatics-workshop/) running from December 6-7th.

**Authors**: [Robyn Wright](mailto:robyn.wright@dal.ca) and Morgan Langille

This tutorial has been written by Robyn Wright and Morgan Langille for the December 2022 IMPACTT workshop. 

### Table of Contents

[1. Co-assembly of reads into contigs](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(IMPACTT-December-2022)-Assembly#1-co-assembly-of-reads-into-contigs)

[2. Mapping of reads onto contigs](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(IMPACTT-December-2022)-Assembly#2-mapping-of-reads-onto-contigs)

[3. Binning of contigs](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(IMPACTT-December-2022)-Assembly#3-binning-of-contigs)

[4. Quality control and assignment of taxonomy to bins](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(IMPACTT-December-2022)-Assembly#4-quality-control-and-assignment-of-taxonomy-to-bins)

## Introduction

The main goal of this tutorial is to introduce students to the assembly of genomes from metagenomic reads (Metagenome Assembled Genomes/MAGs).   As with assigning taxonomy to metagenomic reads, there is not a one-size-fits-all pipeline for assembling MAGs. MAG assembly is incredibly computationally intensive, and the approach that we are taking here is therefore a very "bare bones" approach designed to demonstrate the main steps involved and give you some familiarity with the methods used. At the end of this tutorial we've provided a few other pipelines for MAG assembly that you may wish to look into if you are looking to assemble MAGs with your own metagenome data.

Throughout this tutorial there will be questions that are aimed at helping students understand the various steps in metagenome assembly and binning. [The answers are found on this page](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(answers;-IMPACTT-2022)).

This tutorial is based on our [Metagenomics SOP](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-Standard-Operating-Procedure-v3) and we are also working on a list of resources and papers that may be useful for beginners (or those that are not beginners!) in the microbiome field [here](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-for-beginners).

### Teaching Objectives
1. Learn how to assemble contigs from pre-processed metagenomic reads
2. Learn how to generate abundance profiles of reads within these contigs
3. Learn how to bin these contigs 
4. Learn about some common approaches for assessing the quality of the bins and taxonomic assignment

### Bioinformatic tool citations
Properly citing bioinformatic tools is important to ensure that developers are getting the proper recognition. If you use any of the commands in this tutorial for your own work be sure to cite the relevant tools listed below!

* **Megahit** ([website](https://github.com/voutcn/megahit), [paper](https://doi.org/10.1093/bioinformatics/btv033))
* **Bowtie2** ([website](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml), [paper](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3322381/))
* **GNU Parallel** ([website](https://www.gnu.org/software/parallel/), [paper](https://www.usenix.org/system/files/login/articles/105438-Tange.pdf))
* **Samtools** ([website](http://www.htslib.org/), [paper](https://pubmed.ncbi.nlm.nih.gov/33590861/))
* **Concoct** ([website](https://concoct.readthedocs.io/en/latest/), [paper](https://pubmed.ncbi.nlm.nih.gov/25218180/))
* **CheckM** ([website](https://ecogenomics.github.io/CheckM/), [paper](https://genome.cshlp.org/content/25/7/1043))
* **GTDB-toolkit** ([website](https://github.com/Ecogenomics/GTDBTk), [paper](https://doi.org/10.1093/bioinformatics/btac672))

### Activate conda environment
As previously, in this tutorial we have included a conda environment that contains all of the required bioinformatic tools!

You can activate this environment using the following command:
```
conda activate assembly
```

When you are finished this tutorial you can deactivate the conda environment using:
```
conda deactivate
```

## 1. Co-assembly of reads into contigs

First make the directory and copy across the reads that we processed in the taxonomic tutorial:
```
mkdir assembly
cp -r taxonomic/kneaddata_out assembly
cd assembly
```

Run megahit:
```
R1=$( ls kneaddata_out/*_1.fastq | tr '\n' ',' | sed 's/,$//' )
R2=$( ls kneaddata_out/*_2.fastq | tr '\n' ',' | sed 's/,$//' )
megahit -1 $R1 \
        -2 $R2 \
        --min-contig-len 1000 \
        --num-cpu-threads 4 \
        --presets meta-large \
        --memory 0.8 \
        -o megahit_out \
        --verbose
```

## 2. Mapping of reads onto contigs

Make a bowtie2 database of the contigs:
```
bowtie2-build megahit_out/final.contigs.fa megahit_out/final.contigs
mkdir bam_files
cp /home/ubuntu/CourseData/Module4/Data/sample_ids.txt .
```

Map the contigs to the samples to generate abundance profiles:
```
for SAMPLE in `awk '{print $1}' sample_ids.txt`
do

    # do the bowtie mapping to get the SAM file:
    bowtie2 --threads 4 \
            -x megahit_out/final.contigs \
            -1 "kneaddata_out/"$SAMPLE"_R1_subsampled_kneaddata_paired_1.fastq" \
            -2 "kneaddata_out/"$SAMPLE"_R1_subsampled_kneaddata_paired_2.fastq" \
            --no-unal \
            -S bam_files/$SAMPLE.sam

    # convert the resulting SAM file to a BAM file:
    samtools view -F 4 -bS bam_files/$SAMPLE.sam > bam_files/$SAMPLE-RAW.bam

    # sort and index the BAM file:
    samtools sort bam_files/$SAMPLE-RAW.bam -o bam_files/$SAMPLE.bam
    samtools index bam_files/$SAMPLE.bam

    # remove temporary files:
    rm bam_files/$SAMPLE.sam bam_files/$SAMPLE-RAW.bam

done
```

## 3. Binning of contigs

Cut contigs into smaller parts:
```
conda activate concoct_env
cut_up_fasta.py megahit_out/final.contigs.fa -c 10000 -o 0 --merge_last -b contigs_10K.bed > contigs_10K.fa
```

Get coverage of these contigs:
```
concoct_coverage_table.py contigs_10K.bed bam_files/*.bam > coverage_table.tsv
```

Run CONCOCT:
```
concoct --composition_file contigs_10K.fa --coverage_file coverage_table.tsv -b concoct_output/ --threads 4
```

Merge sub-contig clustering into original:
```
merge_cutup_clustering.py concoct_output/clustering_gt1000.csv > concoct_output/clustering_merged.csv
```

Extract the bins as original fasta files:
```
mkdir concoct_output/fasta_bins
extract_fasta_bins.py megahit_out/final.contigs.fa concoct_output/clustering_merged.csv --output_path concoct_output/fasta_bins
```

## 4. Quality control and assignment of taxonomy to bins

Get taxonomy and quality information with CheckM:
```
checkm lineage_wf concoct_output/fasta_bins/ -x .fa -t 4 MAGs-CHECKM-WF
checkm tree_qa `pwd`/MAGs-CHECKM-WF -f MAGs-CHECKM.txt
ln -s ~/CourseData/Module4/Data/helper_scripts/ .
python helper_scripts/sort_checkm_output.py
less MAGs-CHECKM-summary.tsv
```




### Other approaches and pipelines

