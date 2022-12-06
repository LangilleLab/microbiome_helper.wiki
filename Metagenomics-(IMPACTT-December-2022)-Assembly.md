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

Throughout this tutorial there will be questions that are aimed at helping students understand the various steps in metagenome assembly and binning. [The answers are found on this page](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(IMPACTT-December-2022)-Answers) (note that we are not marking your answers, they are just to make sure that you understand what you are doing).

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

The first step in the assembly of MAGs is the assembly of the shorter reads from sequencing into contigs. A contig is a contiguous sequence assembled from a set of sequence fragments, and there are different bioinformatic methods for assembling our reads into contigs. For this part of the tutorial we are continuing to use the same samples as we used for taxonomic annotation, and these are all short reads of approximately 100 base pairs each. We are using a tool called ```MEGAHIT``` for this assembly because it allows co-assembly of the reads from multiple samples. This means that rather than the assembly being performed separately for each sample, it is performed on all of the reads from all of the samples at the same time. In this tutorial, we will co-assemble all of the samples together, but in your own analyses you should think about what makes the most sense. Are you expecting microbial taxa to overlap between different samples? Would it make sense to find similar genomes in multiple samples? If you answered "yes" to those questions, then it might be worth thinking about co-assembly. If not, then it is probably worth assembling each sample separately. You may also want to consider assembling the samples from different treatments separately. 

Prior to assembling your samples you would usually run quality checks and remove potentially contaminating sequences, but seeing as we already did that during the Taxonomic annotation tutorial, we can just use the same files. 

First make the directory and copy across the reads that we processed in the taxonomic tutorial as well as a file containing all of the sample ID's:
```
mkdir assembly
cp -r taxonomy/kneaddata_out assembly
cd assembly
cp /home/ubuntu/CourseData/Module4/Data/sample_ids.txt .
```

Now we'll run MEGAHIT on our samples:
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
The arguments here are:
* ```-1``` - The forward reads
* ```-2``` - The reverse reads
* ```--min-contig-len``` - The minimum length in base pairs for contigs that we want to use - 1000 is about the minimum length that you will ever want to use, but sometimes people might increase this to e.g. 2500 or 5000
* ```--num-cpu-threads``` - The number of threads to use
* ```--presets``` - This is for a set of parameters needed within MEGAHIT, and meta-large is suggested for large and complex metagenomes
* ```--memory``` - The amount of available memory that we want to allow MEGAHIT to use - this means it will use up to 80% of the memory available. Keeping this below 100% just means that we would still be able to use the Amazon instance for other things, and could be important if you're sharing a server with other people that might also need to be carrying out some work!
* ```-o``` - The output folder name
* ```--verbose``` - MEGAHIT will print out what it is doing

The main output at this point is a fasta file containing the contigs ```megahit_out/final.contigs.fa```. You can take a look at this with the ```less``` command if you like, and we can also count the number of contigs that we have with ```grep -c ">" megahit_out/final.contigs.fa```.

**Question 1: How many contigs are there in the ```megahit_out/final.contigs.fa``` file?**

## 2. Mapping of reads onto contigs

The next step in the creation of MAGs is to map the reads in our samples onto our contigs. During the taxonomic annotation tutorial, we Bowtie2 was used within Kneaddata to map the reads in our samples to the sequences of known contaminants. Now we'll use Bowtie2 to map the reads onto our contigs so that we can create abundance profiles of the contigs. 

First of all, we'll make a Bowtie2 database with the contigs:
```
bowtie2-build megahit_out/final.contigs.fa megahit_out/final.contigs
```
In this command, we simply give Bowtie2 the location of the fasta file that we want to build the database from, as well as the name for the database files (megahit_out/final.contigs).

And we'll make a folder for our mapping files to go in:
```
mkdir bam_files
```

Now we will map the contigs to the samples to generate abundance profiles:
```
for SAMPLE in `awk '{print $1}' sample_ids.txt`
do

    echo "Sample "$SAMPLE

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
This command is called a ```for loop```. There are versions of for loops in most computing languages and they are really useful for carrying out multiple operations on the same file. In this case, for each of our samples, we are first using Bowtie2 to map the samples to the contigs and output a SAM file containing this information. Next, the SAM file is converted to a BAM file. This BAM file is then sorted and reindexed, and finally, we remove the intermediate files. While we could probably achieve this using ```parallel```, it starts to get a little more complicated using parallel to carry out multiple commands one after the other, and it is easier to see what we are doing when we have the commands in a for loop, like this. Neither approach is necessarily "wrong" or "right" - they are just two different approaches. 

**Question 2: What proportion of the reads from sample HSM6XRQY were mapped to the contigs?**

## 3. Binning of contigs

Next we will bin - or cluster - the contigs to create genome "bins", or MAGs. To do this, we typically use information on the coverage, or abundance, of contigs within samples (that we generated in step two) and the binning algorithms will usually identify patterns in nucleotide composition or k-mer frequencies in order to group together contigs that they think are likely to have originated from the same genome. We are using ```CONCOCT``` for this, but as with every step of this pipeline, there are multiple tools that are capable of carrying this out and may be better or worse in different circumstances. 

The first step is to cut contigs into smaller parts, with a maximum length of 10,000 base pairs, which is aimed at mitigating the effect of potential local assembly errors:
```
conda activate concoct_env
cut_up_fasta.py megahit_out/final.contigs.fa -c 10000 -o 0 --merge_last -b contigs_10K.bed > contigs_10K.fa
```
This script takes:
* The final contigs file
* ```-c``` - The maximum contig length (10,000) 
* ```-o``` - The overlap size allowed between contigs
* ```--merge_last``` - This means that the final part of the contig will be added onto the end of the last contig
* ```-b``` - The bedfile to be created with the locations of the original contigs in relation to the new contigs
* The output file for the cut up contigs

Now we will get the coverage of these new, cut up contigs in our samples:
```
concoct_coverage_table.py contigs_10K.bed bam_files/*.bam > coverage_table.tsv
```
This script takes the mapping information from the BAM files and converts it into abundance values for each contig within each sample.

Next we run CONCOCT, which bins these cut up contigs based on the coverage/abundance information and nucleotide frequency mentioned above:
```
concoct --composition_file contigs_10K.fa --coverage_file coverage_table.tsv -b concoct_output/ --threads 4
```
This is taking:
* ```--composition_file``` - The file containing our cut up contigs
* ```--coverage_file``` - The file containing information on the coverage/abundance of these contigs
* ```-b``` - A folder to write the results to
* ```--threads``` - The number of threads to use

Now that we have information on all of the bins/clusters, we can merge the cut up contig clustering back into the original, potentially longer, contigs:
```
merge_cutup_clustering.py concoct_output/clustering_gt1000.csv > concoct_output/clustering_merged.csv
```
This simply takes the CONCOCT output for our shorter contigs and merges them into a new file

Finally, we can use this clustering information to take the contig sequences and group together those that should be in the same bin/MAG:
```
mkdir concoct_output/fasta_bins
extract_fasta_bins.py megahit_out/final.contigs.fa concoct_output/clustering_merged.csv --output_path concoct_output/fasta_bins
```
This just takes the original MEGAHIT contig fasta file, the CONCOCT output and writes them to a folder. If we take a look in the ```concoct_output/fasta_bins``` folder then we should see some fasta files. 

**Question 3: How many fasta files/bins are there in the ```fasta_bins``` folder?** 

Take a look at the ```concoct_output/fasta_bins``` folder with the ```ls -lh``` command. Have a look at the largest file in the folder. Try using the ```less``` command and the ```grep -c ">" path_to_file```.

**Question 4: How many contigs are there in the largest fasta file?**

## 4. Quality control and assignment of taxonomy to bins

Now that we've made our MAGs, we probably want to assess the quality of these MAGs as well as have a look at the taxonomy of them. To do this, we are going to use ```CheckM```. CheckM uses a database of ubiquitous, single-copy genes in order to assess the quality of the MAGs using two main metrics, completeness and contamination. Completeness and contamination (also called redundancy) are both important when we're assessing the quality of the MAGs that we've assembled. Both scores are calculated based on the presence of the ubiquitous, single-copy marker genes - ones that all bacteria are known to possess - and the completion is a prediction of how complete the genome is likely to be, so whether it possesses a copy of all of the marker genes that are expected. The contamination/redundancy is a measure of whether those marker genes that are expected to be present in only a single copy are duplicated. Typically speaking, a MAG that has >50% completeness and <10% contamination/redundancy is considered to be reasonable, although >90% completeness is desirable. There is a good explanation on completeness and redundancy [here](https://merenlab.org/2016/06/09/assessing-completion-and-contamination-of-MAGs/).

First, we'll run CheckM:
```
checkm lineage_wf concoct_output/fasta_bins/ -x .fa -t 4 MAGs-CHECKM-WF
```
In this command, we're telling CheckM to run it's ```lineage_wf``` on all of the ```.fa``` files within the ```concoct_output/fasta_bins/``` folder. It will do this using 4 threads (```-t 4```) and will write the output to the ```MAGs-CHECKM-WF``` folder. Internally, CheckM will: (1) insert each of the MAGs into a reference genome tree; (2) use the tool ```Prodigal``` to identify genes within each of the fasta bins, and identifies the lineage-specific marker genes for each of the genomes; (3) analyze whether the lineage-specific marker genes are found in each of the genomes; and (4) summarize the quality of each genome bin/MAG.

You can find this output in ```MAGs-CHECKM-WF/storage/bin_stats_ext.tsv```, but we'll just run the following script to get this into a more easily readable format:
```
ln -s ~/CourseData/Module4/Data/helper_scripts/ .
conda activate assembly
python helper_scripts/sort_checkm_output.py
less MAGs-CHECKM-summary.tsv
```
You can open this file either using the ```less``` command, or by downloading it via your browser and opening it in Excel, or something similar (which will probably be much easier to visualise). 

From the output of this, you will see that in the "Marker lineage" column, each of the MAGs (Bins) say "root (UID1)". This means that there CheckM wasn't able to classify them taxonomically. You will also see in the "Completeness" column that they all say "0.00", so we can tell that the MAGs weren't classified taxonomically because they didn't have any of the marker genes that CheckM is looking for. This isn't really too surprising, because we typically need a high sample depth in order to assemble MAGs from our reads and these samples were sub-sampled to only 25,000 reads per sample. We wouldn't have been able to run this tutorial on the full samples on the Amazon instances that we are using, but I already ran through the same steps on the full samples on our lab server, so we'll go ahead and copy the output across to our current directory:
```
ln -s ~/CourseData/Module4/Data/full_MAG_output/
```

If you take a look in the ```full_MAG_output``` directory using the ```ls``` command then you should see the same files as you created with the CheckM commands above. If you take a look in the new ```MAGs-CHECKM-summary.tsv``` file with the ```less``` command, can you see some MAGs  that have a taxonomic classification, and that have a completeness of above zero?

In the ```full_MAG_output``` directory you should also see another folder called ```gtdbtk_out```. You might have noticed in the CheckM output that most of the taxonomic classifications were only at the kingdom (k__Bacteria) or the order (e.g. o__Clostridiales) level, and this is because CheckM only contains a limited number of genomes for comparison. Another tool, called the [Genome Taxonomy Database toolkit (gtdbtk)](https://ecogenomics.github.io/GTDBTk/index.html), contains many more genomes and is good for classifying MAGs to the lowest level possible. It requires more memory to run than we have available, but I already ran it on the MAGs made from the full samples like so:
```
gtdbtk classify_wf --genome_dir concoct_output/fasta_bins/ --extension fa --out_dir gtdbtk_out --cpus 24
gtdbtk de_novo_wf --genome_dir concoct_output/fasta_bins/ --bacteria --extension fa --out_dir gtdbtk_out_tree --cpus 24 --outgroup_taxon p__Altarchaeota
```
Note that this won't work if you try to run it on the Amazon instances, but the first of these commands classifies all of our MAGs, and the second inserts the MAGs into an existing phylogenetic tree that contains all genomes that are in the [Genome Taxonomy Database](https://gtdb.ecogenomic.org/). 

The main output from ```classify_wf``` is ```gtdbtk_out/gtdbtk.bac120.summary.tsv```, which you can look at with the ```less``` command. You should see that you have some species level classifications for the MAGs here. We'll go ahead and combine this with the CheckM output so that we can compare the two:
```
python helper_scripts/combine_checkm_gtdb_output.py
```
You can either look at the output file, ```summary-CHECKM-gtdbtk.tsv``` using the ```less``` command, or you might like to download it using the file browser. The python script has combined the output for both CheckM and GTDB and has also sorted the MAGs so that the most complete ones are at the top. You should see that the most complete MAG, number 115, has a contamination of 1.45%. 

**Question 5: If you were keeping only the MAGs with >90% completeness and <10% contamination/redundancy, how many MAGs would you be left with?**
**How about if you kept the MAGs with >50% completeness and <10% contamination/redundancy?**

Finally, we'll visualise the MAGs that are >50% complete with <10% redundancy. We'll use a script that's modified from one that I used for a different project for this:
```
python helper_scripts/plot_mag_tree.py 
```

**Question 6: Take a look at the most complete MAGs and the Kraken2/Bracken output. Do the most complete MAGs make sense to you based on the community profiles output by Kraken2/Bracken? Are there any taxa missing? If there are, why do you think this might be?**

There are some other statistics on this plot, which I'll give a brief description of here:

* **GC (%)** - The GC, or Guanine-Cytosine, content is the percentage of bases in the MAG contigs that are either Guanine or Cytosine (nitrogen-containing). This content can vary both between species as well as within individual genomes and a number of factors are expected to contribute to this variation.
* **Genome size (Mb)** - This is the size of the bin/MAG/genome in megabases (Mb). Typical bacterial genome sizes vary between roughly 0.6 to 8 Mb.
* **# contigs** / **Longest contig** / **N50 (contigs)** - These metrics will typically be looked at together when assessing the quality of an assembly. The N50 is the sequence length of the shortest contig that makes up 50% of the total assembly length, and the larger this is, the better, as it means that we have fewer gaps within the total sequence of the MAG and that there are typically more overlaps between the contigs. Likewise with the longest contig; the longer the better. When we look at the number of contigs, a smaller number is often better. If we are able to assembly a genome with fewer contigs then they are usually longer and we tend to get better assemblies (higher completeness and lower contamination/redundancy), rather than having lots of short contigs that lead to a fragmented assembly. If you think of the original genome for a bacterium as being like a jigsaw puzzle then it will be much easier to put the puzzle back together if we have fewer, larger pieces without lots of duplicated, smaller parts. 

**Question 7: Are there any MAGs with unusually small or large genome sizes? How do you think the completion or contamination/redundancy contributes to this?**

## Bonus tutorial

If you've finished working through everything here and would like to do something extra, then we also have a functional annotation tutorial that you can work through *if you would like to*. 

### Other approaches and pipelines

Note that we haven't touched on functional analysis of MAGs at all here. There are a bunch of different things that we might be interested in, e.g. general metabolism, antibiotic resistance or virulence genes present in the MAGs, etc. Also, as mentioned previously, the approach we've used here is very "bare bones" and there are several more comprehensive pipelines and ways that we could refine (remove some of the contigs in order to reduce the contamination/redundancy) the bins/MAGs that we get at the end. These are some other tools that we recommend taking a look at:

* We typically use [Anvi'o](https://anvio.org/) for MAG assembly and binning, and have previously modified [this pipeline](https://merenlab.org/data/tara-oceans-mags/) for our own projects. We're currently working on an Anvi'o Standard Operating Procedure (SOP) for Microbiome Helper and will update this when it is live. 
* We have found [PathoFact](https://microbiomejournal.biomedcentral.com/articles/10.1186/s40168-020-00993-9) to be useful for identifying AMR genes, toxins and virulence factors in MAGs
* It is worth noting that a hybrid assembly of long and short metagenomic reads often yields better assembly statistics - in this kind of approach the long reads will often span multiple genomic regions while short reads tend to be more accurate than long reads. This means that the long reads can be used as a "scaffold" for the short reads to be aligned to, and the short reads can be used to correct errors in the long reads. There are multiple bioinformatic methods being developed for this type of assembly, and we are also working on a SOP for this.
