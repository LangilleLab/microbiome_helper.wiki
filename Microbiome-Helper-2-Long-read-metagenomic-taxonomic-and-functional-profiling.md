**Authors:** Nidhi Gohil<br>
**Modifications by:** NA

> **Please note: We are still testing/developing this so use with caution :) 

PB-metagenomics-tools offer several pipelines for taxonomic profiling that use Sourmash (decomposes reads into k-mers), Minimap-MEGAN (aligns HiFi reads with Minimap and summarizes with MEGAN-LR), and Diamond-MEGAN (translation alignment to the nr db and summarizes with MEGAN-LR). Both Minimap-MEGAN and Diamond-MEGAN help profile annotations from NCBI and GTDB, and outputs NCBI taxonomic counts in kraken (kreport) and metaphlan (mpa) formats, which is a plus if the PacBio data needs to be compared with Illumina Kraken-profiled data for the same set of samples. 
Overall, I like to go with Diamond-MEGAN pipeline as it also performs functional classification and provides annotations based on multiple databases (EC, SEED, InterPro2GO, eggNOG), with a new KEGG option available.


## Initial points

The options below are not necessarily best for your data; it is important to explore different options, especially at the read QC stage.
* You should check that only the FASTAs of interest are being specified at each step (e.g. with the `ls` command). While converting FASTQ to FASTA, make sure that the renaming is done correctly. 

## Requirements


### Requirements for running:

Memory and disk space requirements:
Running this pipeline using the default settings should require <60GB of memory. Approximately 150GB disk space is required for the DIAMOND-indexed NCBI-nr database. Additionally, depending on the size of the HiFi reads fasta file, 40-200GB disk space may be required per sample (using the default setting for hit_limit:--top 5):

* Very large HiFi reads fasta files (>2 million reads @ 10kb) can produce protein-SAM outputs 100-180GB in size, which can result in RMA files 20-35GB in size (150-215GB total).
* Smaller HiFi reads fasta files (<1 million reads @ 8kb) can produce protein-SAM outputs 40-80GB in size, which can result in RMA files 6-11GB in size (40-90GB total).

After completion, the large protein-SAM files can be deleted. The protein-SAM files are not removed automatically in case different formats of RMA files need to be produced by the user.
**The run time and the size of output protein-SAM files can be greatly reduced by changing the hit_limit setting to -k 5 instead (see [Configuring the Analysis](https://github.com/PacificBiosciences/pb-metagenomics-tools/blob/master/docs/Tutorial-Taxonomic-Profiling-Diamond-Megan.md#CTA) section below)** .

### Repository and dependencies:

* Taxonomic-Profiling-Diamond-Megan directory (https://github.com/PacificBiosciences/pb-metagenomics-tools/tree/master)
Clone this directory.

* Anaconda(https://docs.anaconda.com/anaconda/)/[Conda](https://docs.conda.io/projects/conda/en/latest/index.html)
* Snakemake(https://snakemake.readthedocs.io/en/stable/)
In order to run a snakemake workflow, you will need to have an anaconda or conda installation. Conda is essential because it will be used to install the dependencies within the workflow and setup the correct environments.

Snakemake will also need to be installed. Snakemake v8+ is now required, and the workflows have been tested using v8.25.

You can install the snakemake environment file in the main directory [snakemake-environment.yaml](https://github.com/PacificBiosciences/pb-metagenomics-tools/blob/master/snakemake-environment.yml) to obtain snakemake v8.25 and the packages required for cluster execution.
> > To install snakemake 8.25+, try the provided conda environment file via conda env create -f snakemake-environment.yml, and then activate this environment via conda activate pb-metagenomics-tools to run the workflows.

Alternatively, instructions for installing snakemake using conda can be found [here](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html).

* MEGAN6 community edition (version 6.19.+) (https://software-ab.cs.uni-tuebingen.de/download/megan6/welcome.html)
To obtain MEGAN6 community edition, clone the directory as follow:
``git clone https://github.com/husonlab/megan-ce.git`` 
The sam2rma and rma2info binaries are required for this pipeline. Both binaries should be present in the tools bin distributed with MEGAN. The full path to sam2rma and rma2info must be specified in ``config.yaml``. The binaries will be slightly different between the community and ultimate editions. 
**If you want to access KEGG annotations, use the ultimate edition.

The newest MEGAN mapping file for NCBI-nr accessions should also be downloaded from the [MEGAN download page](https://software-ab.cs.uni-tuebingen.de/download/megan6/megan-map-Feb2022.db.zip). It must be unpacked to use it. The current unpacked file is ~7GB. The full path to the unpacked database file (ending with .db) must be specified in config.yaml. Note that there is one file for the community edition, and one for the ultimate edition. If you want access to KEGG annotations, use the ultimate edition.MEGAN6 community edition or ultimate edition should be downloaded from the [MEGAN download page](https://software-ab.informatik.uni-tuebingen.de/download/megan6/welcome.html). The sam2rma and rma2info binaries are required for this pipeline. Both binaries should be present in the tools bin distributed with MEGAN. The full path to sam2rma and rma2info must be specified in config.yaml. The binaries will be slightly different between the community and ultimate editions. If you want to access KEGG annotations, use the ultimate edition.

The newest MEGAN mapping file for NCBI-nr accessions should also be downloaded from the [MEGAN download page](https://software-ab.informatik.uni-tuebingen.de/download/megan6/welcome.html). It must be unpacked to use it. The current unpacked file is ~7GB. The full path to the unpacked database file (ending with .db) must be specified in config.yaml. Note that there is one file for the community edition, and one for the ultimate edition. If you want access to KEGG annotations, use the ultimate edition.


* NCBI-nr database (ftp://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/nr.gz)
## 1. First Steps
* **PacBio platforms output demultiplexed HiFi data in fastq.gz format. The PB-metagenomic-pipeline input requires the data to be converted to FASTA format. **

### 1.1 Join lanes together (only some Illumina)

Concatenate multiple lanes of sequencing together (e.g. for NextSeq550 data; NS2000 does not need this). If you do **NOT** do this step, remember to change ```cat_lanes``` to ```raw_data``` in the further commands below that have assumed you are working with the most common type of metagenome data.

```
concat_lanes.pl raw_data/* -o cat_lanes -p 4
```

### 1.2 Inspect read quality

Run ```fastqc``` to allow manual inspection of the quality of sequences.

```
mkdir fastqc_out
fastqc -t 4 cat_lanes/* -o fastqc_out/
```

And run ```multiqc``` on this output.

```
multiqc fastqc_out/ -o multiqc
```

This allows you to look at the `fastqc` output for all files together, and will generate a html file in `multiqc/multiqc_report.html`.

Note that these steps do not filter out any low quality reads, they simply allow you to look at the quality of your samples. The aim of this step is to see whether anything has gone wrong with your samples; the subsequent ```kneaddata``` steps will allow you to remove low quality reads.

### 1.3 (Optional) Stitch F+R reads

Stitch paired-end reads together with PEAR (summary of stitching results are written to "pear_summary_log.txt"). Note: it is important to check the % of reads assembled. It may be better to concatenate the forward and reverse reads together if the assembly % is too low (see step 2.2).

```
run_pear.pl -p 4 -o stitched_reads cat_lanes/*
```

> If you don't stitch your reads together at this step you will need to unzip your FASTQ files before continuing with the below commands.

## 2. Read Quality-Control and Contaminant Screens

### 2.1 Running KneadData

Use ```kneaddata``` to run pre-processing tools. First Trimmomatic is run to remove low quality sequences. Then Bowtie2 is run to screen out contaminant sequences. Below we are screening out reads that map to the human or PhiX genomes. Note KneadData is being run below on all unstitched FASTQ pairs with ```parallel```, you can see our quick tutorial on this tool [here](https://github.com/LangilleLab/microbiome_helper/wiki/Quick-Introduction-to-GNU-Parallel). For a detailed breakdown of the options in the below command see [this page](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-Sequencing-Pre-processing). The forward and reverse reads will be specified by "_1" and "_2" in the output files, ignore the "R1" in each filename. Note that the ```\``` characters at the end of each line are just to split the command over multiple lines to make it easier to read.

Depending on what you are sequencing, you will need to choose a different Bowtie2 database. This should contain the PhiX genome and, if you are looking at a host-associated microbiome, the host genome (or something close to it, if none is available). There are several available on the Bowtie2 website [here](https://benlangmead.github.io/aws-indexes/bowtie), or we have some optional instructions on constructing one here.

<details>
<summary><h5>Construct Bowtie2 database</h3></summary>

This is an example for creating a database with the chicken *Gallus gallus* and PhiX genomes.

First, download the NCBI RefSeq assembly summary:
```
wget ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/assembly_summary_refseq.txt
```

Have a look in this file. You'll see that it contains information on all of the genomes in NCBI RefSeq - we often need reference genomes for constructing various kinds of databases, so it's useful to get familiar with what is available on NCBI. You'll see that each assembly/accession has information on the NCBI taxonomy ID, whether it's a complete genome, whether it's a reference or representative genome, and a link to where we can find the associated files. Because the samples we are using are from chickens, we're going to look for the files that are associated with the chicken Gallus gallus:
```
grep "Gallus gallus" assembly_summary_refseq.txt
```

The first one has "reference genome" in the first column, so that's what we'll use. Copy the link that starts `https://ftp.ncbi/.....` into a new browser window. You will see a bunch of different file types, so find the one that ends `_genomic.fna.gz`, right click, and click "Copy Link Address". Now use the `wget` command to download this to your instance.

Now we're going to do the same with PhiX. PhiX is added as a sequencing control and is often removed before we're given back our samples, but it's good to make sure.
1. Use grep to search for "phiX174"
2. Go to the link that you find
3. Download the _genomic.fna.gz file using wget

Now we'll combine these two files into one:
```
cat GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b_genomic.fna.gz GCF_000819615.1_ViralProj14015_genomic.fna.gz > chicken_Gallusgallus_phiX174.fna.gz
```

And finally, we'll build our Bowtie2 database:
```
mkdir bowtie2_db
bowtie2-build chicken_Gallusgallus_phiX174.fna.gz bowtie2_db/chicken_Gallusgallus_phiX174 --threads 1
```

This will take about ten minutes to run.

</details>

Run kneaddata:
```
parallel -j 1 --link --eta 'kneaddata -i {1} -i {2} -o kneaddata_out/ \
    -db BOWTIE2_DB --trimmomatic /usr/local/prg/Trimmomatic-0.36/ \
    -t 4 --trimmomatic-options "SLIDINGWINDOW:4:20 MINLEN:50" \
    --bowtie2-options "--very-sensitive --dovetail" --remove-intermediate-output' \
    ::: cat_lanes/*_R1.fastq ::: cat_lanes/*_R2.fastq
```

> Make sure that you replace `BOWTIE2_DB` with the name of the database that you are using! This should have no file extension, so if my folder containing my database was named `bowtie2_databases` had the following files: ```GRCh38_PhiX.1.bt2  GRCh38_PhiX.2.bt2  GRCh38_PhiX.3.bt2  GRCh38_PhiX.4.bt2  GRCh38_PhiX.rev.1.bt2  GRCh38_PhiX.rev.2.bt2```
Then you would replace `BOWTIE2_DB` with `bowtie2_databases/GRCh38_PhiX`

> If you have unpaired reads, as you would when using the tutorial data, you will need to use the `-un` flag instead of `-i`. 

> If you have installed `trimmomatic` via conda/mamba then you won't need to use the `--trimmomatic` flag. 

**Optional:** If you stitched the F+R reads together above, then use the following version.
    
```
parallel -j 1 --link 'kneaddata -un {} -o kneaddata_out/ \
    -db BOWTIE2_DB --trimmomatic /usr/local/prg/Trimmomatic-0.36/ \
    -t 4 --trimmomatic-options "SLIDINGWINDOW:4:20 MINLEN:50" \
    --bowtie2-options "--very-sensitive --dovetail" --remove-intermediate-output' \
    ::: stitched_reads/*.assembled.fastq
```

Clean up the output directory (helps downstream commands) by moving the discarded sequences to a subfolder:

```
mkdir kneaddata_out/contam_seq
mkdir kneaddata_out/unmatched_seq
mv kneaddata_out/*_contam*.fastq kneaddata_out/contam_seq
mv kneaddata_out/*_unmatched*.fastq kneaddata_out/unmatched_seq
```

> Note that you will not need to run the `unmatched_seq` commands if you only have unpaired reads.

You can produce a logfile summarizing the kneadData output with this command:

```
kneaddata_read_count_table --input kneaddata_out --output kneaddata_read_counts.txt
```

> If you are having issues with running Kneaddata and all of your reads are being output as unmatched despite the fastq headers in both files matching, you may want to try using an older version of Kneaddata. It seems that this issue has been [around for a while](https://forum.biobakery.org/t/all-paired-end-read-unmatched/2895/32), and that the simplest fix is to use an older version of Kneaddata. I have found that version 0.7.4 works as expected.

### 2.2 (Optional) Rename kneaddata output files

This is just some code that you can use if you would like to. In this example, I am replacing `_1.fastq` with `_R1.fastq`, `_2.fastq` with `_R2.fastq`, and `_L001_R1_001_` with `_` (note that if your file formats are different then you may want/need to modify this, or not use it at all!):
```
cd kneaddata_out

for f in *.fastq; do
    newf="${f//"_1.fastq"/"_R1.fastq"}"
    mv $f $newf
    done
    
for f in *.fastq; do
    newf="${f//"_2.fastq"/"_R2.fastq"}"
    mv $f $newf
    done
    
for f in *.fastq; do
    newf="${f//"_L001_R1_001_"/"_"}"
    mv $f $newf
    done

cd ..
```

### 2.3 Concatenate unstitched output (omit if data stitched above)

If you did not stitch your paired-end reads together with PEAR, then you can concatenate the forward and reverse FASTQs together now. Note this is done after quality filtering so that both reads in a pair are either discarded or retained. It's important to only specify the "paired" FASTQs outputted by ```kneaddata``` in the below command.

```
concat_paired_end.pl -p 4 -o cat_reads kneaddata_out/*_paired_*.fastq 
```

You should check over the commands that are printed to screen to make sure the correct FASTQs are being concatenated together.

## Next steps

Now that you've carried out the initial steps, you can carry out taxonomic or functional annotation, or assemble MAGs:
* [Taxonomic annotation with Kraken 2](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Annotation-of-reads-with-Kraken2-(and-taxonomic-profiling-with-Bracken))
* Functional annotation
* [MAG assembly](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-MAG-assembly,-binning,-and-curation-with-Anvi'o)
***
