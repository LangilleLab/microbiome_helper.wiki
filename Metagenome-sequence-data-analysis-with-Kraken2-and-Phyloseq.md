This tutorial is for the [2023 ICG bioinformatics workshop](https://www.impactt-microbiome.ca/bioinformatics-workshop/) running from May 24th-25th with access to Acenet servers.

**Authors**: Robyn Wright and Morgan Langille

## Table of Contents

1. Initial setup

2. Running Kraken2 using batch job submission

3. Running Bracken

4. Visualizing the results using Phyloseq in R

5. Optional additional material

# Introduction

The main goal of this tutorial is to introduce students to the taxonomic profiling of metagenomic data from microbiome samples. We want to emphasize that there is not a one-size-fits-all pipeline for analyzing MGS data. For example some individuals may opt to examine their data using a marker-based approach such as MetaPhlAn3 while others may opt to use a kmer based strategy such as Kraken2+Bracken (that we will be using here). 

Throughout this tutorial there will be questions are aimed at helping students understand the various steps in reference based metagenomic profiling. [The answers are found on this page]().

This tutorial is based on our [Metagenomics SOP](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-Standard-Operating-Procedure-v3) and we are also working on a list of resources and papers that may be useful for beginners (or those that are not beginners!) in the microbiome field [here](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-for-beginners).

# Initial setup

Usually the first steps in metagenome analysis would involve: (1) Quality control - checking that all of the reads are of sufficient quality to use in our analysis - and primer trimming - removal of any of the primers/adapters used in sequencing; (2) removal of unwanted reads - we usually check that there are no PhiX reads left over from the sequencing (usually added into Illumina sequencing runs for internal quality control) and may also remove any host-associated reads, for example, in human studies we would usually remove reads that map to the human genome; and (3) joining of the forward and reverse reads. Both of the first two steps can be performed using Kneaddata. The third step could be with a program that checks for matches between the reads, but as metagenome reads often don't have a large - or any - overlap, we may just simply concatenate the reads together. We don't have time for these steps in todays workshop, but you can read/work through a [previous workshop that we ran](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(taxonomic-annotation;-IMPACTT-2022)) for a more complete overview of metagenome sequencing analysis. 

First go to Jupyter Lab and open up a terminal session (go to the launcher and click 'Terminal').

The first thing that we will do is give ourselves access to the data, which is currently in a shared area of the servers by running this:
```{bash}
ln -s ~/projects/def-sponsor00/SHARED/microbiome_metagenome/* .
```
If you now list everything that is in this directory (using ```ls```) you should see a number of files and folders showing up in a turquoise colour. We haven't created a copy of these files, but we've created a link to them so that we can see them without typing in the full path to them (like creating a link to a folder on our Desktop). 

If you take a look at the files in the ```subsampled_reads``` directory, you'll see 10 different samples in there that match the 16S samples you were looking at earlier. If you have a look at one of the files using the ```head``` command (you can exit by typing ```q```), you'll see the format is the same as for the 16S files with lines for the sequence name, sequence and quality information for each sequence. These files have also been sub-sampled to have only 100,000 sequences per file. This is not typical for metagenomic reads but helps us be able to process them within the short amount of time we have in this workshop; these samples had XX,XXX,XXX-XX,XXX,XXX reads initially. 

# Running Kraken2 using batch job submission

After we have performed quality control on all of our reads the next step is to use [Kraken2](https://ccb.jhu.edu/software/kraken2/) to classify them with taxonomic labels. Kraken2 is one of many popular tools for classifying metagenomic reads into taxonomic profiles. In this case Kraken2 uses a kmer approach to assign reads to specific taxonomic lineages (look back at the lecture slides to remind yourself how kmers are used to classify reads).

There are several choices that we can make when classifying our samples that can have a very significant impact on both the proportion of reads in samples that we are able to classify as well as the taxa that are classified (if a taxon doesn't exist in our database, then we won't be able to classify it in our samples). The biggest choices here are the reference database that we use as well as the confidence threshold. We have recently published a [paper](https://www.microbiologyresearch.org/content/journal/mgen/10.1099/mgen.0.000949) that addresses this in some detail, but we'll summarise some of the most important points below.

As it will take a few minutes for Kraken2 to run, we will just start running the commands and then there are a few things that we should understand about what we're doing.

First of all, we're going to make some directories to hold our results:
```{bash)
mkdir kraken2_kreport
mkdir kraken2_outraw
```

Typically when we run Kraken2 there are two major steps computationally: (1) loading the database into memory, and (2) searching each of the sequences in our file against this database. As Kraken2 is very efficient, the most time-consuming step in this is usually loading the database into memory, and then it usually takes a few minutes for each sample to be run against the database. On the Acenet servers, we share the computational resources with other users. As a few minutes per sample multiplied across all of you in this workshop is much more time than we have, we'll just practice with how to run a single sample each against the database and then we'll provide you with the results for all samples to visualise in R. For this, we'll use the batch job submission that you were shown yesterday.

First we'll create a file for this batch job submission using the [vi](https://www.howtogeek.com/102468/a-beginners-guide-to-editing-text-files-with-vi/) text editor that is pre-installed on most Linux systems:
```{bash}
vi kraken.job
```
This creates a text file called ```kraken.job``` and should open up an editor. Type in ```i``` to enter "insert" mode.

Now copy the following into this:
```{bash}
#!/bin/bash
#SBATCH --job-name=kraken_userYYY
#SBATCH --output=/home/userYYY/kraken.out
#SBATCH --error=/home/userYYY/kraken.err
#SBATCH --mem=10G
#SBATCH --time=0-00:30
#SBATCH --cpus-per-task=4
SAMPLE=BBXXX
CONF=0.0
source /home/userYYY/.bashrc
conda activate ~/projects/def-sponsor00/SHARED/anaconda3/envs/kraken
kraken2 --db  k2_pluspf_08gb_20230314/ --threads 4 --output kraken2_outraw/$SAMPLE_$CONF_minikraken.kraken.txt --report kraken2_kreport/$SAMPLE_$CONF_minikraken.kreport --use-names --confidence $CONF subsampled_reads/$SAMPLE.fastq
```
You should edit all of the instances of "userYYY" to be your user number and you should change the sample name BBXXX to a sample of your choosing. Once you are finished you can type ```esc``` to enter insert mode and then ```:x``` followed by enter to exit this text document while saving the changes you have made. 

In this file we've given a job name, specified file names for the output of the job and for any errors encountered to be written to, set the maximum amount of memory allowed, the maximum time allowed, the maximum number of CPUs or threads and then we've given the sample name (```SAMPLE```), confidence threshold (see below; CONF), set the location that the server can find the installed programs to use (the ```source``` and ```conda activate``` lines) and finally, the kraken2 command to be run. 

Now we can submit this job file:
```{bash}
sbatch kraken.job
```
This should tell us the job number; we can check on the status of this job with ```seff NUM``` or on all jobs with ```squeue```.

While you wait for this job to run you can read a bit more about the kraken2 command below, or carry on to the visualizing the results using Phyloseq section. Once the command has finished you can run Bracken on the output. 

## About the Kraken2 command

- ```--db``` - This option points to the location of the database you want Kraken2 to use for classification. We have already downloaded the minikraken database to the shared area (downloaded from [here](https://benlangmead.github.io/aws-indexes/k2)).
- ```--threads 4``` - This option indicates that we want to use four processors for this Kraken2 job
- ```--output``` - This argument points to the file name we want to output our classifications to.
- ```--report``` - This argument points to the file name we want to output a more detailed classifcation report for each sample. These more in-depth classification reports are required to correct abundance estimates using bracken.
- ```--use-names``` - This indicates we want the classifier to output the taxon names rather than their NCBI IDs.
- ```--confidence``` - This allows us to set the confidence threshold so as reads with a low proportion of their k-mers classified as the taxon will be unclassified in the output (see below).

### Databases

Unlike metagenomic assembly, we will be classifying our sequenced reads based on how similar they are to reads we have already classified in a reference database. In the [Kraken2 manual](https://github.com/DerrickWood/kraken2/wiki/Manual), the Kraken2 developers recommend building a "standard" database that is comprised of the bacterial, archaeal and viral domains as well as the human genome and a collection of known vectors (UniVec_Core). T[here](https://benlangmead.github.io/aws-indexes/k2) are commands given in the manual for doing this, and a relatively up-to-date version of this database is also available for download via the Langmead lab here. This database requires approximately 100 Gb RAM/memory to build, and 40 Gb RAM to run. The Langmead Lab also provides some secondary databases that are capped at different sizes, and also that contain other domains in addition to the bacteria, archaea and viruses. In our preprint, we found that the best database to use with a range of simulated and mock samples (where the real composition of the sample was known) was one that contained all genomes from the [NCBI Reference Sequence Database](https://www.ncbi.nlm.nih.gov/refseq/) (NCBI RefSeq), and can be downloaded from [here](https://www.dropbox.com/sh/lvlz2wpsssvsrad/AAC-BkJja8LvlDoNDB4qgnHNa?dl=0). However, this database is approximately 1.2 Tb and will therefore be too large for many researchers to use. We found that bigger databases weren't always better, and without access to a server with very large amounts of RAM, the best options were smaller, curated databases - we recommend that everyone thinks carefully about this choice prior to use on their own samples, and provided some guidance on this in the preprint.

Because we only have a limited amount of RAM/memory on our instances here, we will be using the Standard-8 database (standard database capped at 8 Gb, which we'll call the minikraken database). The smaller size means that we can run it on workstations with a lower amount of RAM, but this comes at the cost of reduced performance. Also note that by default, kraken uses NCBI taxonomy (and requires a taxonomy structure similar to that of the NCBI taxonomy, where all taxa at all ranks are assigned a taxonomic ID, and the "parent" taxon is known for all), however, there are a number of other databases that users have made using different styles of taxonomy such as the [Genome Taxonomy Database](https://gtdb.ecogenomic.org/).

### Confidence thresholds

As mentioned above, Kraken2, uses exact alignment of k-mers (sub-sequences of length k) to a reference database for query read classification. Because k-mers within a read could map to multiple sequences within the database when using Kraken2, a lowest common ancestor (LCA) approach is used to classify the sequence, and the number of k-mers mapping to a given taxon are calculated as a proportion of the number of k-mers within that sequence that do not have ambiguous nucleotides. This proportion of k-mers mapping to a taxon is called the “confidence”, and there is a confidence threshold that can be set within the program (0 by default), where a taxonomic classification is only taken if it is above this pre-defined threshold. For a short example of this, have a look at ([this figure in the Kraken2 paper](https://genomebiology.biomedcentral.com/articles/10.1186/gb-2014-15-3-r46#Fig1)).

Here, we can see that the query sequence has been broken up into 27 k-mers. 11 of these k-mers are unclassified (shown in white), while 10 have been classified as the blue taxon, 4 as the orange taxon, 1 as the purple taxon and 1 as the red taxon. In this example, the purple taxon is the ancestor of all taxa and the blue is the ancestor of the orange. The sequence will be classified to the leaf node, or the lowest rank possible, and we can use the number of k-mers that were classified to calculate how confident we are in that taxonomic assignment. Our confidence that this sequence belongs to the orange taxon if 4/27, or 0.15. Our confidence that it belongs to the blue taxon is (10+4)/27 = 14/27 = 0.52, and our confidence that it belongs to the purple taxon is the sum of all classified k-mers, so 16/27 = 0.59. By default, the confidence threshold that Kraken uses is 0.00, which would mean that the sequence would be classified as the orange taxon. If we increased the confidence threshold to 0.20 then the sequence would be classified as the blue taxon, and if we increased it to 0.60 or higher then the sequence would be unclassified.

Again, you can see [our paper](https://www.microbiologyresearch.org/content/journal/mgen/10.1099/mgen.0.000949) if you want to see how this impacts the classifications given in more detail (and for more guidance on this), but as the confidence threshold is increased, fewer reads will be classified, but we can be more certain that the reads that are classified are classified correctly. To some extent, the "best" confidence threshold to use will depend on your research question and whether you are more concerned with ensuring that you identify all taxa that you possibly can (no false negatives), or that all of the taxa that you do identify are actually in the sample (no false positives). If you are running your own samples, then it may be worth taking a small (representative) subset and running them with a few different thresholds to see how the confidence threshold impacts this.

### Back to the Kraken2 output

Hopefully now that you've read about databases and confidence thresholds, the Kraken2 command has finished running.

Now we will take a look at some of the output files from Kraken2. First take a look at the file in the kraken2_kreport folder with the less command. The first few lines should look something like this:
```{bash}
99.96  99962   99962   U       0       unclassified
  0.04  38      0       R       1       root
  0.04  38      4       R1      131567    cellular organisms
  0.02  24      3       D       2           Bacteria
  0.01  11      1       P       1224          Pseudomonadota
  0.01  6       0       C       28211           Alphaproteobacteria
  0.01  6       1       O       356               Hyphomicrobiales
  0.01  5       1       F       41294               Nitrobacteraceae
  0.00  4       0       G       374                   Bradyrhizobium
  0.00  1       0       S       44255                   Bradyrhizobium oligotrophicum
  0.00  1       1       S1      1245469                   Bradyrhizobium oligotrophicum S58
  0.00  1       1       S       2840469                 Bradyrhizobium sediminis
  0.00  1       0       G1      2631580                 unclassified Bradyrhizobium
  0.00  1       1       S       2782641                   Bradyrhizobium sp. 170
  0.00  1       1       S       1437360                 Bradyrhizobium erythrophlei
```

The columns here are (from the [Kraken2 manual](https://github.com/DerrickWood/kraken2/wiki/Manual)):
| Column Number      | Data Type     |
| :------------- | :----------: |
| 1 | The percentage of sequences covered by the clade rooted at this taxon |
| 2 | The number of sequences covered by the clade rooted at this taxon |
| 3 | The number of sequences assigned directly to this taxon |
| 4 | A rank code, indicating (U)nclassified, (R)oot, (D)omain, (K)ingdom, (P)hylum, (C)lass, (O)rder, (F)amily, (G)enus, or (S)pecies |
| 5 | NCBI taxonomic ID number |
| 6 | Indented scientific name |

You should notice first that we have a very large proportion of unclassified reads. In the example output above, 99.96% of sequences were unclassified while only 0.04% of sequences were classified. The output is hierarchical, so going down, we can see that 68.94% of sequences were from cellular organisms (so almost all of the classified sequences), and 68.94% were Bacterial sequences. If we look at the second and third columns for the Bacteria, we can see that 588 of the 33,101 sequences that were classified as Bacteria weren't classified to any rank lower than Bacteria (Domain rank).

The reason that we have so few reads classified here is because we've used the smallest Kraken2 database. We typically find that as the size of the database increases, so does the proportion of reads that can be classified because there's a higher chance that something similar to each of your reads exists in the database. Unfortunately the full RefSeq database is far too big to use in this workshop (it's ~1.2 TB), but that's what we've used to classify the samples for the data that you're using in the Phyloseq part of the workshop, below. 

# Running Bracken

# Visualizing the results using Phyloseq in R

Now we're going to explore the results a bit in R. Go to loaded modules (the hexagon) and search Rstudio if it doesn't already appear as an option. Click load and it should appear in the main window. Now launch it.

Import the packages:
```{R}
.libPaths("/project/def-sponsor00/R/lib")
library(phyloseq)
library(vegan)
library(ggplot2)
library(randomcoloR)
library(gridExtra)
```

Import the metadata:
```{R}
#import metadata and set the row names to be the SampleID
metadata = read.csv('Blueberry_metadata_reduced.tsv', sep='\t')
rownames(metadata) = metadata$SampleID
metadata = metadata[,-1]
```

Import the taxonomy information:
```{R}
#import the taxonomy information and set the row names to be the species name
tax = read.csv('tax_file_species_reduced_for_bracken.csv')
rownames(tax) = tax[,1]
tax <- tax[,-1]
```

Import the bracken output:
```{R}
#import the bracken output at confidence = 0.1 and drop the other columns (we are only keeping the number of reads assigned to each species, not the relative abundance or taxonomy ID and level information)
bracken = read.csv('merged_output_0.1.species.bracken', sep='\t')
row.names(bracken) = bracken$name
drop = c('name', 'taxonomy_id', 'taxonomy_lvl')
for (i in 1:length(colnames(bracken))) {
  if (grepl("bracken_frac", colnames(bracken[i]), fixed = TRUE)) {
    drop = c(drop, (colnames(bracken)[i]))
  }
}
bracken_red = bracken[,!(names(bracken) %in% drop)]

#rename the columns from what bracken has them by default to match the sample names in the metadata file
new_column_names = c()
for (i in 1:length(colnames(bracken_red))) {
  new_column_names = c(new_column_names, strsplit(colnames(bracken_red)[i], "_")[[1]][1])
} 
colnames(bracken_red) = new_column_names
```

Convert the taxonomy information, metadata and bracken output to a phyloseq object:
```{R}
#filter the taxonomy table to include only the species that are in the bracken table
tax_red = subset(tax, rownames(tax) %in% rownames(bracken_red))
#convert the taxonomy table to a phyloseq object and set the row names
taxonomy = tax_table(tax_red)
taxa_names(taxonomy) <- rownames(tax_red)
#import the bracken table, metadata and taxonomy information to a single phyloseq object
physeq = phyloseq(otu_table(bracken_red, taxa_are_rows = TRUE), sample_data(metadata), taxonomy)
```

First we'll perform all of the normalisations that we will want to use at some point
```{R}
physeq_rare <- rarefy_even_depth(physeq, sample.size = min(sample_sums(physeq)), replace = TRUE, trimOTUs = TRUE, verbose = TRUE) #rarefy to the lowest sample depth
physeq_relabun  <- transform_sample_counts(physeq, function(x) (x / sum(x))*100) #convert to relative abundance
```

## Stacked bar plots

### Domain

```{R, results='hide', fig.keep='all'}
palette = distinctColorPalette(30)
rnk = "ta1"
ps.rank = tax_glom(physeq_relabun, taxrank=rnk, NArm=FALSE)
rank.sum = tapply(taxa_sums(ps.rank), tax_table(ps.rank)[, rnk], sum, na.rm=TRUE)
top30 = names(sort(rank.sum, TRUE))[1:30]
ps.rank = prune_taxa((tax_table(ps.rank)[, rnk] %in% top30), ps.rank)

plot_bar(ps.rank, fill=rnk) + facet_wrap(c(~Description_1, ~Description_3), scales="free_x", nrow=1) + theme(legend.text=element_text(size=5), legend.key.size = unit(0.3, "cm")) + guides(fill=guide_legend(ncol=1)) + scale_fill_manual(values=palette)
```

#### Phylum

```{R, results='hide', fig.keep='all'}
palette = distinctColorPalette(30)
rnk = "ta3"
ps.rank = tax_glom(physeq_relabun, taxrank=rnk, NArm=FALSE)
rank.sum = tapply(taxa_sums(ps.rank), tax_table(ps.rank)[, rnk], sum, na.rm=TRUE)
top30 = names(sort(rank.sum, TRUE))[1:30]
ps.rank = prune_taxa((tax_table(ps.rank)[, rnk] %in% top30), ps.rank)

plot_bar(ps.rank, fill=rnk) + facet_wrap(c(~Description_1, ~Description_3), scales="free_x", nrow=1) + theme(legend.text=element_text(size=5), legend.key.size = unit(0.3, "cm")) + guides(fill=guide_legend(ncol=1)) + scale_fill_manual(values=palette)
```

## Alpha diversity

Richness (observed ASVs), Chao1, Simpsons & Shannon diversity.</br>
The diversity measures can't be calculated on numbers that aren't integers, so we can't calculate these for the relative abundance or CLR transformed data.

Per sample:
```{R, results='hide', fig.keep='all'}
plot_richness(physeq_rare, measures=c("Observed", "Chao1", "Simpson", "Shannon"))
```

Per group (bulk vs rhizosphere):
```{R, results='hide', fig.keep='all'}
plot_richness(physeq_rare, x="Description_1", measures=c("Observed", "Chao1", "Simpson", "Shannon")) + geom_boxplot()
```

Per group (forest vs managed):
```{R, results='hide', fig.keep='all'}
plot_richness(physeq_rare, x="Description_3", measures=c("Observed", "Chao1", "Simpson", "Shannon")) + geom_boxplot()
```

## Beta diversity ordination plots

Bray-Curtis dissimilarity:
```{R, results='hide', fig.keep='all'}
ps = physeq_rare
ps.ord <- ordinate(ps, "PCoA", "bray")
plot_ordination(ps, ps.ord, type="samples", color="Description_1", shape="Description_3")
distance <- phyloseq::distance(ps, method="bray", weighted=F)
adonis2(distance ~ sample_data(ps)$Description_1*sample_data(ps)$Description_3)
```

# Optional additional material