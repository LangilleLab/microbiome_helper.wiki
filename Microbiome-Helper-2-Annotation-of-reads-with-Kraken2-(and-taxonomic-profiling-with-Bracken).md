**Authors:** Robyn Wright,<br>
**Modifications by:** NA <br>
**Based on initial versions by:** André Comeau, Dhwani Desai and Gina Filloramo ([Metagenomics Standard Operating Procedure v3](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-Standard-Operating-Procedure-v3))

> **Please note: We are still testing/developing this so use with caution :)**

### 1. Use Kraken2 to obtain "raw" taxonomy profiles

Use Kraken2 with memory-/time-saving parameters to create the taxonomic profiles using the NCBI RefSeq Complete database for identification. Kraken2 assigns taxonomy to all reads (vs. marker-gene approaches such as MetaPhlAn) and so we use that information here and for later constructing the stratified functional output. Note that here we are using a very large (~1.2 TB) reference database that will be prohibitive for most users (since it requires >1.2 TB of RAM). This can be substituted for one of the smaller [pre-compiled Kraken2 databases](https://benlangmead.github.io/aws-indexes/k2), or one of the other databases that we have provided [on Dropbox here](https://www.dropbox.com/sh/lvlz2wpsssvsrad/AAC-BkJja8LvlDoNDB4qgnHNa?dl=0) or you can follow our instructions for creating your own custom database (link coming soon). You can read some further discussion on choosing the best database that you are able to given any computational restraints in our [preprint](https://www.biorxiv.org/content/10.1101/2022.04.27.489753v1).

First, copy the Kraken2 database to the mounted **ramdisk** in your **scratch** location (on SSD drive) to put the database directly into RAM, which speeds up processing enormously as the database normally has to be read for each sample:

```
cp -r /home/shared/RefSeqV214_5Oct2022_AllBacArcVir_CompEuk_KrakOther/ /scratch/ramdisk/
```

Second, create the output directories:

```
mkdir kraken2_outraw
mkdir kraken2_kreport
```

Then run Kraken2 with the ```--memory-mapping``` mode which looks for the database in memory instead of loading it from the disk. Note that, aside from the underlying database used, the most important parameter which determines the quality of your results is the **confidence threshold** and we are using a value of 0.5 - there are several considerations when choosing a confidence threshold to use, such as whether you are more concerned with ensuring that you don't miss any taxa (no false negatives) or that you don't identify taxa that weren't actually there (no false positives), and the best confidence threshold to use also depends on which database you are using. We provide guidance on choosing an appropriate threshold in our [preprint](https://www.biorxiv.org/content/10.1101/2022.04.27.489753v1). 

We recommend initially choosing a representative subset of your samples and running them with a few different confidence thresholds - this will allow you to see at what point the proportion of reads classified really starts to drop off, as well as whether there is a point at which you no longer see taxa that you know to be in your samples. The appropriate threshold to use will depend a lot on the environment that your samples are from and the database that you are using.

```
parallel -j 1 'kraken2 --db /scratch/ramdisk/RefSeqV214_5Oct2022_AllBacArcVir_CompEuk_KrakOther/ \
    --threads 4 --output kraken2_outraw/{/.}.kraken.txt --report kraken2_kreport/{/.}.kreport \
    --use-names --confidence 0.5 --memory-mapping {}' \
    ::: cat_reads/*.fastq
```

### 2. Correct "raw" Kraken2 taxonomy output with Bracken

The raw numbers output by Kraken2 are always supposed to be corrected afterwards with Bracken. Below are the examples for running the genus- and phylum-level corrections, but you can go through all levels by changing the ```-l``` flag (remember to change the output file extension such as ".genus.bracken" each time you change levels or it will overwrite previous files). 

> **Important**: Bracken annoyingly creates a temp file of the KReport in the same origin directory and appends a "Bracken" label to it (ie: makes a `*_bracken.kreport` file for each sample) - you have to delete those files, between each level that you make new outputs for, or the below commands will make extra/incorrect collated Bracken files (since works off of all .kreport files in the folder). Also note that we are also requiring at least 10 reads to have mapped to any specific taxon (```-t 10```) in order to filter out some of the false-positive noise (Bracken-recommended default).

```
mkdir bracken_out

parallel -j 4 'bracken -d /scratch/ramdisk/RefSeqV214_5Oct2022_AllBacArcVir_CompEuk_KrakOther/ \
    -i {} -o bracken_out/{/.}.genus.bracken \
    -r 150 -l G -t 10' \
    ::: kraken2_kreport/*.kreport
```

```
rm kraken2_kreport/*_bracken.kreport

parallel -j 4 'bracken -d /scratch/ramdisk/RefSeqV214_5Oct2022_AllBacArcVir_CompEuk_KrakOther/ \
    -i {} -o bracken_out/{/.}.phylum.bracken \
    -r 150 -l P -t 10' \
    ::: kraken2_kreport/*.kreport
```

### 3. Collate the Bracken results

We can now use an additional Bracken script (in the ```analysis_scripts``` folder of your Bracken install) to collate the result files (one per sample) into final summary files (one per level). Note below are again the examples for just the genus- and phylum-level files.

```
mkdir bracken_out_merged

combine_bracken_outputs.py --files bracken_out/*.genus.bracken -o bracken_out_merged/merged_output.genus.bracken
combine_bracken_outputs.py --files bracken_out/*.phylum.bracken -o bracken_out_merged/merged_output.phylum.bracken
```

Note that if you are using Python 3.x.x then you may get an error here of something like ```TypeError: 'dict_keys' object is not subscriptable```. If you do, then you can simply edit some of the lines in the ```combine_bracken_outputs.py``` as such:
Line 113: ```sys.exit("Taxonomy IDs not matching for species %s: (%s\t%s)" % (name, taxid, sample_counts[name].keys()[0]))``` -> ```sys.exit("Taxonomy IDs not matching for species %s: (%s\t%s)" % (name, taxid, list(sample_counts[name].keys())[0]))```
Line 133: ```taxid = sample_counts[name].keys()[0]``` -> ```taxid = list(sample_counts[name].keys())[0]```