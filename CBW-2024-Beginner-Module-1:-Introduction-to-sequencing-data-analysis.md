# Module 1: Introduction to sequencing data analysis

## Creating directories and moving around using the command line

```
ls
pwd
cd workspace
mkdir bmb_module1
cd bmb_module1
pwd
cd ..
ls
pwd
cd bmb_module1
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
mkdir test_data
mv 206534.fastq.gz test_data/
ls
ls test_data
mv *.fastq.gz test_data/
ls test_data
ls
ls -lh test_data
```

## Zip and unzip these files

```
gunzip test_data/20 #press tab to complete - seeing all options. Continue typing and then press tab to choose one
ls -lh test_data
gzip test_data/20 #press tab to complete
gzip test_data/206538.fastq.gz #what happens if we try to zip a file that is already zipped?
gunzip test_data/*
```

## Create new tar archive of files

```
tar -czvf test_data.tar.gz test_data/
ls -lh
ls -lh test_data/
less test_data.tar.gz 
#q
```

## Unzip tar archive

```
tar -xvf test_data.tar.gz
ls test_data/
```

## Look at fasta and fastq files with less

```
less test_data/206538.fastq #q
cp -r ~/CourseData/MIC_data/BMB_data/test_data_fasta/ .
less test_data_fasta/206538.fasta
#what is the difference?
less test_data_fasta/206538.fasta | wc -l
less test_data/206538.fastq | wc -l
grep -c ">" test_data_fasta/206538.fasta 
#grep -c "@206538" test_data/206538.fastq #how might we modify this command to look at number of sequences in fastq file?
#why does just having "@" give a higher number?
#need full "@206538"
```

## Install Anaconda

(This will need to already be done? But we can mention it)

You can follow the instructions [here](https://docs.anaconda.com/free/anaconda/install/linux/).
```
curl -O https://repo.anaconda.com/archive/Anaconda3-2024.02-1-Linux-x86_64.sh
bash Anaconda3-2024.02-1-Linux-x86_64.sh
#hold down enter key until you get to the end of the agreement
#type yes
#confirm location by pressing enter
#yes
#now close and reopen the window - you'll need to log back in the same way as you did before!
```

## Conda environments

Give some overview of conda environments

```
#make sure that you change back to the directory you were working from every time!
cd workspace/bmb_module1
conda create -n bmb_module1
#y
conda activate bmb_module1
```

## Install fastqc and multiqc

```
conda install bioconda::fastqc
#y
#test this by typing which fastqc - it should show you the location that it's installed in
#try typing which multiqc - does it work?
conda install bioconda::multiqc
#y
#does typing which multiqc work now?
```

## Perform quality control on fastq files

```
mkdir fastqc_out
fastqc -t 4 test_data/*.fastq -o fastqc_out
multiqc fastqc_out --filename multiqc.html
```
Now go to: http://mic.uhn-hpc.ca/
First click on fastqc_out/206534_fastqc.html to open it
Now look at multiqc.html
What is the GC% of the samples?
What % of the samples are duplicate reads? Is this what you expected?
Now look at the Sequence Counts section
Which sample has the most reads?
How many unique and duplicate reads are in sample 206536?
Look at the Sequence Quality Histograms. Do these seem good to you? Why or why not? Does this seem normal?
Look at the top overrepresented sequence. If you want to see what it is, paste it into the "Enter accession number(s), gi(s), or FASTA sequence(s)" box [here](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastn&PAGE_TYPE=BlastSearch&LINK_LOC=blasthome) and click on the blue "BLAST" button at the bottom of the page. All of the top hits are Bacteroides (finegoldii, caccae, stercoris, etc). These samples are from HMP2 IBD gut samples, so this seems normal!
Adapter Content - these samples have already been QC filtered and had the adapters removed, so this is not unexpected, but in normal samples you might expect to see these.

If you've done this!
How about trying the QC on the data we'll be using for this workshop. You can create a symlink to it like so:
```
ln -s ~/CourseData/MIC_data/BMB_data/raw_data/ .
ls #what do you notice about the colour of the text?
mkdir fastqc_raw_data_out
fastqc -t 4 raw_data/*.fastq.gz -o fastqc_raw_data_out #note that fastqc works on zipped or unzipped files
multiqc fastqc_raw_data_out --filename multiqc_raw_data.html
```
Note that files with _R1 are forward reads and those with _R2 are reverse. What do you notice between them? Why do you think that might be?
Do all of the samples have the same number of reads in forward and reverse reads?
When you look at the Sequence Quality Histograms you'll see two clusters. If you hover over the lines you can see the sample names. What do you notice?
Have a look again at the top overrepresented sequence. What is it? Uncultured bacterium.

## Install QIIME2

If you got this far, we're going to install the program that we'll be using for the rest of today and some of tomorrow. 
If you want more of a challenge, go to the webpage and find the instructions there. 

```
conda deactivate
wget https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.2-py38-linux-conda.yml
conda env create -n qiime2-2024.2 --file qiime2-amplicon-2024.2-py38-linux-conda.yml
conda activate qiime2-2024.2  
rm qiime2-amplicon-2024.2-py38-linux-conda.yml
```