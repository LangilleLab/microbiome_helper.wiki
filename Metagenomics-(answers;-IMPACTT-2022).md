These are answers for the [2022 IMPACTT bioinformatics workshop](https://www.impactt-microbiome.ca/bioinformatics-workshop/) running from May 30th - June 1st.

**Authors**: Robyn Wright and Morgan Langille

This tutorial has been adapted from the previous 2021 version written for the 2021 Canadian Bioinformatics Workshop by Jacob Nearing and Morgan Langille.

The answers shown here are for the [Metagenomic Taxonomic Composition Tutorial](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(taxonomic-annotation;-IMPACTT-2022)) and the [Metagenomic Functional Composition Tutorial](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(functional-annotation;-IMPACTT-2022)).

**I am still working on this page.**

## Taxonomic composition

**Question 1: Based on the above line counts can you tell how many reads should be in the reverse FASTQs? Remember that a standard convention is to mark the reverse FASTQs with the characters ```R2```**

The number of reads should be the same in the reverse FASTQs as it is in the forward FASTQs. 

**Question 2: Take a look at ```kneaddata_read_counts.txt```: how many reads in sample CSM7KOMH were dropped?**
XXX.

**Question 3: It's reasonable that the processed data was provided by IBDMDB since their goal is to provide standardized data that can be used for many projects. However, why is it important that _normally_ all raw data be uploaded to public repositories?**

There are a few different reasons that it's important that all raw data be uploaded to repositories, primarily that someone else should be able to verify your results by repeating exactly what you did, but also the best standards for processing sequencing data are constantly evolving and someone else may want to look at something different in those samples. For example, you may have looked at only the bacterial reads in your samples, but someone else may be interested in the archaeal, fungal or viral reads. 

**Question 4: What does the text ```{1/.}.kraken.txt``` and ```{1/.}.kreport``` do in the above command? (Hint look at our above discussion of parallel).**

It removes the directory (```cat_reads/```) and file suffix (```.fastq```) from the file names, and also adds on ```.kraken.txt``` or ```.kreport``` to these file names. 

**Question 5: How many more reads in each sample are classified using the full RefSeq database (RefSeqCompleteV205) than with the minikraken database (with no confidence threshold)?**
*Hint: you can use the ```less``` command to look at both the .kreport and the .kraken.txt files. 

For example...

**Question 6: How many more reads in each sample are classified using a confidence threshold of 0.0 compared with a confidence threshold of 0.1 for the minikraken database?**

For example...

**Question 7: Take a look at the raw output for the same sample but run with a confidence threshold of 0.1. Was the first read classified? Why or why not?**

For example...

**Question 8: How would you go about figuring out the total number of species we found within our ten different samples?**

You can simply count the number of lines within the Bracken summary files, like so:
```
wc -l bracken_out_merged/merged_output_minikraken.species.bracken
wc -l bracken_out_merged/merged_output_RefSeqCompleteV205.species.bracken
```

Remember that these files also have a header row, so we'll need to subtract one from each, giving XX species in the MiniKraken-classified samples and XX species in the RefSeqCompleteV205-classified samples.

**Question 9: How does the number of species classified by each of the confidence thresholds differ, and how does it differ between the minikraken and the RefSeqCompleteV205 databases?**

## Functional composition

**Question 1: How many protein sequences did the sequence ```CB1APANXX170426:1:1101:2664:65700/2``` align with in the sample CSM7KOMH? Which alignment/alignments have the lowest E-value/highest bitscore?**

**Question 2: What is the RPKM contributed to the sample CSM79HR8 for the EC:6.3.5.2 contributed by Bacteroides intestinalis?**

**Question 3: What is the name of the enzyme with the EC number EC:6.1.1.19?**

**Question 4: How many total pathways were identified?**

**Question 5: how many taxa contribute to the pathway ```PANTO-PWY```?**

**Question 6: Which samples is the Streptococcus genus found in?**

The Streptococcus genus is only found in the CD samples.

**Question 7: Are there any pathways that are only found in one sample and not the other?**

This is a bit difficult to tell with so many lines (and would be even more difficult in a sample that hadn't had the reads down-sampled). If we want to, we can go back to the files and double check anything that we think we see there, either using the ```less``` command, or we can also use the ```grep``` command to find all lines containing a particular work. You can use it like this:
```grep "PWY-6385" pathways_out/path_abun_strat.tsv```

If you add the ```-c``` flag to this command, it will count the number of times a word appears in a file, for example:
```grep - "CSM79HR8" pathways-stratified-SankeyFormat.txt```