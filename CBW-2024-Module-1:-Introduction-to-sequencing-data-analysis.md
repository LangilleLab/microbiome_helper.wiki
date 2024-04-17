# Module 1: Introduction to sequencing data analysis

## Creating directories and moving around using the command line

```
ls
pwd
mkdir module1
cd module1
pwd
cd ..
ls
pwd
cd module1
ls
pwd
```

## Use wget to download files

```
wget https://www.ibdmdb.org/downloads/raw/HMP2/16S/2018-01-08/206534.fastq.gz
wget https://www.ibdmdb.org/downloads/raw/HMP2/16S/2018-01-08/206536.fastq.gz
wget https://www.ibdmdb.org/downloads/raw/HMP2/16S/2018-01-08/206538.fastq.gz
#take a look at the webpage https://www.ibdmdb.org/downloads/raw/HMP2/16S/2018-01-08/
#talk about there being lots of different repositories of data, some more complicated to use and download from than others!
ls
```

## Move these files to the directories

```
mkdir raw_data
mv 206534.fastq.gz raw_data/
ls
ls raw_data
mv *.fastq.gz raw_data/
ls raw_data
ls -lh raw_data
```

## Zip and unzip these files

```
gunzip raw_data/20 #press tab to complete - seeing all options. Continue typing and then press tab to choose one
ls -lh raw_data
gzip raw_data/20 #press tab to complete
gzip raw_data/206538.fastq.gz #what happens if we try to zip a file that is already zipped?
gunzip raw_data/*
```

## Create new tar archive of files

```
tar -czvf raw_data.tar.gz raw_data/
ls -lh
ls -lh raw_data/
less raw_data.tar.gz 
#q
```

## Unzip tar archive

```
tar -xvf raw_data.tar.gz
ls raw_data/
```

## Look at fasta and fastq files with less

```
less raw_data/206538.fastq
cp -r raw_data_fasta/ .
less raw_data_fasta/206538.fasta
#what is the difference?
less raw_data_fasta/206538.fasta | wc -l
less raw_data/206538.fastq | wc -l
grep -c ">" raw_data_fasta/206538.fasta 
#grep -c "@206538" raw_data/206538.fastq #how might we modify this command to look at number of sequences in fastq file?
#why does just having "@" give a higher number?
#need full "@206538"
```

## Install Anaconda

(This will need to already be done? But we can mention it)

You can follow the instructions [here](https://docs.anaconda.com/free/anaconda/install/linux/).
```
curl -O https://repo.anaconda.com/archive/Anaconda3-2024.02-1-Linux-x86_64.sh
bash Anaconda3-2024.02-1-Linux-x86_64.sh
conda init
```
Close and reopen terminal

## Conda environments

Give some overview of conda environments

```
conda create -n amplicon
#y
conda activate amplicon
```

## Install fastqc and multiqc

```
conda install bioconda::fastqc
conda install bioconda::multiqc
```

## Perform quality control on fastq files

```
mkdir fastqc_out
fastqc -t 4 raw_data/*.fastq.gz -o fastqc_out
multiqc fastqc_out --filename multiqc.html
```

## Install QIIME2

If you got this far, we're going to install the program that we'll be using for the rest of today and some of tomorrow. 
If you want more of a challenge, go to the webpage and find the instructions there. 

```
wget https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.2-py38-linux-conda.yml
#pip uninstall importlib_metadata 
#conda install conda-forge::importlib-metadata
conda env create -n qiime2-2024.2 --file qiime2-amplicon-2024.2-py38-linux-conda.yml
rm qiime2-amplicon-2024.2-py38-linux-conda.yml
```