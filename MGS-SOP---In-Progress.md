Below is the quick and dirty description of our recommended metagenomics pipeline. See the sidebar menu for more detailed descriptions.  
    
_Note that this workflow is continually being updated. If you want to use the below commands be sure to keep track of them locally._   
    
_Last updated: 4 Oct 2017 (see "revisions" above for earlier versions)_   

Important points to keep in mind:
* The below options are not necessarily best for your data; it is important to explore different options, especially at the read quality filtering stage.
* If you are confused about a particular step be sure to check out the pages under ```Metagenomic Resources``` on the right side-bar.
* You should check that only the FASTQs of interest are being specified at each step (e.g. with the ```ls``` command). If you are re-running commands multiple times or using optional steps the input filenames and/or folders could differ.
* The tool ```parallel``` comes up several times in this workflow. Be sure to check out our tutorial on this tool [here](https://github.com/LangilleLab/microbiome_helper/wiki/Quick-Introduction-to-GNU-Parallel).
* You can always run ```parallel``` with the ```--dry-run``` option to see what commands are being run to double-check they are doing what you want!

*This workflow starts with raw paired-end MiSeq or NextSeq data in demultiplexed FASTQ format assumed to be located within a folder called `raw_data`*     
    
1. (Optional) Concatenate multiple lanes of sequencing together (e.g. for NextSeq data). If you do this step remember to change "raw_data" to "concat_data" below.

```
concat_lanes.pl raw_data/* -o concat_data -p 4
```

2. Run ```fastqc``` to allow manual inspection of the quality of sequences.

```
mkdir fastqc_out
fastqc -t 4 raw_data/* -o fastqc_out/
```

3. (Optional) Stitch paired-end reads together (summary of stitching results are written to "pear_summary_log.txt"). Note: it is important to check the % of reads assembled. It may be better to concatenate the forward and reverse reads together if the assembly % is too low (see step 6).

```
run_pear.pl -p 4 -o stitched_reads raw_data/*
```

 _If you don't stitch your reads together at this step you will need to unzip your FASTQ files before running the below command._
  
4. Use ```kneaddata``` to run pre-processing tools. First Trimmomatic is run to remove low quality sequences. Then Bowtie2 is run to screen out contaminant sequences. Below we are screening out reads that map to the human or PhiX genomes. Note kneaddata is being run below on all FASTQ pairs with ```parallel```, you can see our quick tutorial on this tool [here](https://github.com/LangilleLab/microbiome_helper/wiki/Quick-Introduction-to-GNU-Parallel). For a detailed breakdown of the options in the below command see [this page](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-Sequencing-Pre-processing).
    
```
parallel -j 1 'kneaddata -i {1} -i {2} -o kneaddata_out/ \
-db /home/shared/bowtiedb/GRCh38_PhiX --trimmomatic /usr/local/prg/Trimmomatic-0.36/ \
-t 4 --trimmomatic-options "SLIDINGWINDOW:4:20 MINLEN:50" \
--bowtie2-options "--very-sensitive --mm --dovetail" --remove-intermediate-output' \
 ::: subsampled_fastqs/*_R1.fastq ::: subsampled_fastqs/*_R2.fastq
```

5. (Optional) Rarify Filtered MGS FASTQs - this can be helpful if you are concerned about differences in read depth among your samples influencing your results. See [this page](https://github.com/LangilleLab/microbiome_helper/wiki/Subsampling-Metagenomic-FASTQs) for details.

6. (Optional) If you did not stitch your paired-end reads together with ```pear```, then you can concatenate the forward and reverse FASTQs together now. Note this is done after quality filtering so that both reads in a pair are either discarded or retained. It's important to only specify the "paired" FASTQs outputted by ```kneaddata``` in the below command.

```
concat_paired_end.pl -p 4 -o cat_reads kneaddata_out/*_paired_*.fastq 
```

7. Run ```humann2``` with ```parallel``` to calculate abundance of UniRef90 gene families and MetaCyc pathways.

```
parallel -j 4 'humann2 --threads 1 --input {} --output humann2_out/{/.}' ::: cat_reads/*fastq
```

8. Join HUMAnN2 output per sample into one table.

```
humann2_join_tables --input humann2_out/ --file_name pathabundance --output humann2_pathabundance.tsv
```

8. Convert from MetaPhlAn2 to STAMP profile file.

        metaphlan_to_stamp.pl metaphlan_taxonomy.txt > metaphlan_taxonomy.spf

9. Run pre-HUMAnN DIAMOND search (Note the input FASTQs will be in "cat_reads" if you ran step 6):
  
        mkdir pre_humann  
        ls trimmomatic_filtered/* | parallel --eta -j 0 --load 90% diamond blastx -p 1 -d /home/shared/kegg/diamond_db/kegg.reduced -q {} -o pre_humann/{/.}.txt --quiet

10. Run HUMAnN (link files to HUMAnN "input" directory and then run HUMAnN with scons command). Note that you can run this in parallel with `-j` option (e.g. scons -j 4), but I have found this often causes HUMAnN to unexpectedly error. Note that "/home/shared/humann-0.99/" is the location of HUMAnN on our virtual box. You should install this into your own home directory if you are running it on a different system (esp. if there are multiple users).
  
        rm /home/shared/humann-0.99/input/*txt 
        rm /home/shared/humann-0.99/output/*
    
        ln -s $PWD/pre_humann/* /home/shared/humann-0.99/input/
        cd /home/shared/humann-0.99/
        scons
  
11. Convert HUMAnN output to STAMP format

        cd output/
        humann_to_stamp.pl 04b-hit-keg-mpm-cop-nul-nve-nve.txt > humann_modules.spf
        humann_to_stamp.pl 04b-hit-keg-mpt-cop-nul-nve-nve.txt > humann_pathways.spf
        humann_to_stamp.pl 01b-hit-keg-cat.txt > humann_kos.spf
