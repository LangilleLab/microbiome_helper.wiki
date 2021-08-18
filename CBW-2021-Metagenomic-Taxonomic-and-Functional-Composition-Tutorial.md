This tutorial is for the 2021 Canadian Bioinformatics Workshop running from X - X.

**Authors**: Jacob Nearing and Morgan Langille

This tutorial has been adapted from the previous 2018 version written by Morgan Langille and Gavin Douglas.

### Table of Contents

## Introduction

The main goal of this tutorial is to introduce students to different approaches for the taxonomic profiling and functional profiling or metagenomic data from microbiome samples. Throughout this tutorial we will emphasize that there is not a one-size-fits-all pipeline for analyzing MGS data. For example some individuals may opt to examine their data using a marker-based approach such as MetaPhlAn3 while others may opt to use a kmer based strategy such as Kraken2+Braken. Furthermore, in a subsequent module in this workshop students will also learn about another approach for examine microbiome data using metagenomic assembly and binning.

Throughout this tutorial there will be questions are aimed at helping students understand the various steps in reference based metagenomic profiling. [The answers are found on this page]

### Teaching Objectives
1. Become familiar with raw shotgun metagenomics data
2. Learn how to use [GNU Parallel](https://www.gnu.org/software/parallel/) to easily run commands on multiple files
3. Learn common approaches to pre-processing MGS data
4. Learn how to generate taxonomic profiles from your MGS data using both kmer based strategies [Kraken2]() + [Braken]().
5. Learn how to generate functional profiles using MMseqs2 in combination with Kraken2.

### Bioinformatic tool citations
Properly citing bioinformatic tools is important to ensure that developers are getting the proper recognition. If you use any of the commands in this tutorial for your own work be sure to cite the relevant tools listed below!

* **Bowtie2** ([website](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml), [paper](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3322381/))
* **FASTQC** ([website](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/))
* **GNU Parallel** ([website](https://www.gnu.org/software/parallel/), [paper](https://www.usenix.org/system/files/login/articles/105438-Tange.pdf))
* **kneaddata** ([website](https://bitbucket.org/biobakery/kneaddata/wiki/Home))
* **Microbiome Helper** ([website](https://github.com/LangilleLab/microbiome_helper/wiki), [paper](http://msystems.asm.org/content/2/1/e00127-16))
* **MinPath** ([website](http://omics.informatics.indiana.edu/MinPath/), [paper](http://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1000465))
* **Kraken2** ([website](https://ccb.jhu.edu/software/kraken2/), [paper](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1891-0)
* **Bracken** ([website](https://ccb.jhu.edu/software/bracken/), [paper](https://peerj.com/articles/cs-104/)
* **MMseqs2** ([website](https://github.com/soedinglab/mmseqs2), [paper](https://www.nature.com/articles/nbt.3988)

### Activate conda environment
[Anaconda] or for short conda is a power tool used to managed different environments within your computer. Many bioinformatic tools can be installed using conda as it can significantly reduce the amount of leg work required when setting up the proper dependencies and versioning of tools. As such in this tutorial we have included a conda environment that contains all of the required bioinformatic tools for this tutorial!

You can activate this environment using the following command:

```
source activate CBW_2021_MGS
```
When you are finished this tutorial you can deactivate the conda environment using:

```
conda deactivate
```

### Introducing GNU Parallel
Often in bioinformatics research we need to run files corresponding to different samples through the same pipeline. You might be thinking that you can easily copy and paste commands and change the filenames by hand, but this is problematic for two reasons. Firstly, if you have a large sample size this approach will simply be unfeasible. Secondly, sooner or later you will make a typo! Fortunately, [GNU Parallel](https://www.gnu.org/software/parallel/) provides a straight-forward way to loop over multiple files. This tool provides an enormous number of options: some of the key features will be highlighted below.

First we will need to download the zip folder containing our test data:

```
wget https://www.dropbox.com/s/58grzx1ir7o8d3k/gnu_parallel_examples.zip?dl=1 -O gnu_parallel_examples.zip
unzip gnu_parallel_examples.zip
``` 

We can now safely remove the zip file and move into the gnu_parallel_examples folder.
```
rm gnu_parallel_examples.zip
cd gnu_parallel_examples
```

Firstly, whenever you're using ```parallel``` it's a good idea to use the ```--dry-run``` option, which will print the commands to screen, **but will not run them**.

This command is a basic example of how to use ```parallel```:

```
parallel --dry-run -j 2 'gzip {}' ::: example_files/fastqs/*fastq
```

This command will run ```gzip``` (compression) on the test files that are in ```example_files/fastqs/```. There are 3 parts to this command:

1. The options passed to GNU Parallel: ```--dry-run -j 2```.
    The ```-j``` option specifies how many jobs should be run at a time, which is 2 in this case. This means that both of the commands printed out will be run at the same time. This is what makes parallel so powerful as it allows you to manipulate multiple files at the same time. 

**NOTE you should avoid trying to run more jobs at once than there are available processors on your workstation**
The workstations that we are working on have a total of 4 CPUs! This will vary depending on the hardware you are working on. 

2. The commands to be run: ```'gzip {}'```. The syntax ```{}``` stands for the input filename that is the last part of the command.

3. The files to loop over: ```::: example_files/fastqs/*fastq```. Everything after ```:::``` is interpreted as the files to read in!

Remove ```--dry-run``` from the above command and try running it again. This should result in both fastq files located in ```example_files/fastqs/``` to be compressed in gzip format. You can recognize this compression type as the files will always end in ```.gz```.

Sometimes multiple files need to be in given to the same command you're trying to run in parallel. As an example of how to do this, take a look at the paired-end FASTQ files in this example folder:

```
ls example_files/paired_fastqs/*fastq
```

The "R1" and "R2" in the filenames specify forward and reverse reads respectively. If we wanted to concatenate the forward and reverse files together (paste them one after another into a single file for each pair) we could use the below command:
```
parallel --dry-run -j 2 --link 'cat {1} {2} > {1/.}_R2_cat.fastq' ::: example_files/paired_fastqs/*R1.fastq ::: example_files/paired_fastqs/*R2.fastq
```

There are a few additions to this command:
1. Two different sets of input files are given, which are separated by ```:::``` (the first set is files matching *R1.fastq and the second set is files matching *R2.fastq).
2. The ```--link``` option will allow files from multiple input sets to be used in the same command in **order**. ```{1}``` and ```{2}``` stand for a input file from the first and second set respectively.
3. Finally, the output file was specified as ```{1/.}_R2_cat.fastq```. The ```/``` will remove the full path to the file and ```.``` removes the extension.

It's important to check that each samples' files are being linked correctly when the commands are printed to screen with the ```--dry-run``` option. If the commands look ok then try running them without ```--dry-run``` now!

You can return to the higher directory with this command:

```
cd ..
```

Finally one thing to keep in mind when running slow command with ```parallel``` is that you can keep track of their progress (e.g. how many are left to run and the average runtime) with the ```--eta``` option.