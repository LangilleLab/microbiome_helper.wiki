## Introduction

This tutorial outlines how to process 16S rRNA sequencing data with the DADA2 pipeline. This tutorial is based on the [DADA2 Big Data Tutorial](https://benjjneb.github.io/dada2/bigdata.html) and our [previous 16S tutorial](https://github.com/LangilleLab/microbiome_helper/wiki/16S-tutorial-(chemerin)). We have written R scripts to allow the DADA2 pipeline to be run from the command-line.

### Requirements
* Basic unix skills (This is a good introductory tutorial: http://korflab.ucdavis.edu/bootcamp.html).
* The exact commands we'll be running assume that you're running this tutorial on our [Ubuntu Desktop virtual box](https://github.com/mlangill/microbiome_helper/wiki/MicrobiomeHelper-Virtual-Box). If you are running it elsewhere just be aware you will need to change the file paths. If you are not using our virtual box you will need:
    * [cutadapt](http://cutadapt.readthedocs.io/en/stable/guide.html)
    * [DADA2 R package](https://benjjneb.github.io/dada2/)
    * [GNU parallel](https://www.gnu.org/software/parallel/)
    * [Microbiome Helper wrapper scripts](https://github.com/LangilleLab/microbiome_helper)
    * [QIIME](http://qiime.org/install/install.html)
    * [R](https://www.r-project.org/)

### Background
Amplicon sequencing is a common method of identifying which taxa are present in a sample based on amplified marker genes. This approach contrasts with shotgun metagenomics where all the DNA in a sample is sequenced. The most common marker gene used for prokaryotes is the 16S ribosomal RNA gene. It features regions that are conserved among these organisms, as well as variable regions that allow distinction among organisms. These characteristics make this gene useful for analyzing microbial communities at reduced cost compared to shotgun metagenomics approaches. Only a subset of variable regions are generally sequenced for amplicon studies and you will see them referred to as V3-V4 (i.e. variable regions 3 to 4) in scientific papers. For this tutorial we will process V6-V8 amplified sequences.

This tutorial dataset was originally used in a project to determine whether knocking out the protein [chemerin](https://en.wikipedia.org/wiki/Chemerin) affects gut microbial composition. Originally 116 mouse samples acquired from two different facilities were used for this project (**only a subset of samples were used in this tutorial dataset, for simplicity**). Metadata associated with each sample is indicated in the mapping file (map.txt). In this mapping file the genotypes of interest can be seen: wildtype (WT), chemerin knockout (chemerin_KO), chemerin receptor knockout (CMKLR1_KO) and a heterozygote for the receptor knockout (HET). Also of importance are the two source facilities: "BZ" and "CJS". It is generally a good idea to include as much metadata as possible, since this data can easily be explored later on.

## Pre-processing

DADA2 infers the error rates from the reads themselves and will have trouble if primer sequences are included in the reads so we first need to remove these sequences.

```
parallel --eta --link --jobs 4 --noswap \
  'cutadapt \
    --pair-filter any \
    --no-indels \
    --discard-untrimmed \
    -g ACGCGHNRAACCTTACC \
    -G ACGGGCRGTGWGTRCAA \
    -o primer_trimmed_fastqs/{1/.}.gz \
    -p primer_trimmed_fastqs/{2/.}.gz \
    {1} {2} \
    > primer_trimmed_fastqs/{1/.}_cutadapt_log.txt' \
  ::: fastq/*_R1_*.fastq.gz ::: fastq/*_R2_*.fastq.gz
```

```
python /home/gavin/github_repos/microbiome_helper/parse_cutadapt_logs.py \
       -i primer_trimmed_fastqs/*log.txt
```

```
mkdir primer_trimmed_fastqc_out
fastqc -t 4 primer_trimmed_fastqs/*fastq.gz -o primer_trimmed_fastqc_out/
```

```
Rscript /home/gavin/github_repos/microbiome_helper/dada2_filter.R \
        -f primer_trimmed_fastqs --truncLen 270,210 --maxN 0 \
        --maxEE 3,7 --truncQ 2 --threads 4 --f_match _R1_.*fastq.gz \
        --r_match _R2_.*fastq.gz --verbose &> dada2_filter_log.txt
```

```
Rscript /home/gavin/github_repos/microbiome_helper/dada2_inference.R \
        -f filtered_fastqs/ --seed 4124 -t 4 --verbose &> dada2_inference_log.txt \
        --plot_errors
```

```
Rscript /home/gavin/github_repos/microbiome_helper/dada2_chimera_taxa.R -i seqtab.rds \
        -r /scratch/db/dada2_ref_db/rdp_train_set_16.fa.gz \
        -s /scratch/db/dada2_ref_db/rdp_species_assignment_16.fa.gz \
        -t 4 --verbose &> dada2_chimera_taxa_log.txt
```

```
Rscript /home/gavin/github_repos/microbiome_helper/merge_logfiles.R \
        -i cutadapt_log.txt,dada2_filter_read_counts.txt,dada2_inferred_read_counts.txt,dada2_nonchimera_counts.txt \
        -n cutadapt,filter,infer,chimera
```

```
Rscript /home/gavin/github_repos/microbiome_helper/convert_dada2_out.R -i \
         seqtab_final.rds -b seqtab.biom -f seqtab.fasta --taxa_in tax_final.rds
```

```
biom add-metadata -i seqtab.biom -o seqtab_tax.biom --observation-metadata-fp \ 
        taxa_metadata.txt --observation-header OTUID,taxonomy --sc-separated taxonomy
```

```
biom_to_stamp.py -m taxonomy seqtab_tax.biom > seqtab_tax.spf
```