These are the answers for the [Metagenomic Taxonomic and Functional Composition Tutorial](https://github.com/LangilleLab/microbiome_helper/wiki/CBW-2018-Metagenomic-Taxonomic-and-Functional-Composition-Tutorial) created for the 2018 microbiome data analysis Canadian Bioinformatics Workshop.

1. Yes, there should be the same number of reads in the reverse FASTQ for each sample. So there should be 100000/4 = **25000** for sample CSM79HR8 and 100400/4 = **25100** for sample HSM7J4QT.

* The UniRef90_unknown category corresponds to reads mapped at the nucleotide alignment step that mapped to reads without UniRef90 ids. In contrast, reads in the UNMAPPED category didn't map to anything!

* No you can't since the reported values are reads per kilo-base (RPK); you would need to know the size of each gene family to figure out the number of mapped reads from this table.

* Yes, for instance: ```PWY-7220: adenosine deoxyribonucleotides de novo biosynthesis II```. We have no evidence based on this output file that this pathway is within an individual species - the required genes might just be present across multiple taxa! However, it's also possible that species containing all the requisite enzymes for this pathway simply aren't in the ChocoPhlAn database.

* 58%

* There are 5 independent species identified. You could figure that out a number of ways, but one way would be to type this command:  
  
    ```grep -v "t__" humann2_out/HSM7J4QT/HSM7J4QT_humann2_temp/HSM7J4QT_metaphlan_bugs_list.tsv | grep "s__"```

* There are 232 species across all samples.

* 9 _Bacteroides_ species were identified by ```centrifuge``` and 2 by MetaPhlAn2.

* _Dialister invisus_ has an abundance of 10.26% based on MetaPhlAn2, but wasn't found at all by ```centrifuge```!

* This command would run MetaPhlAn2 on all samples in that directory with ```parallel```:
    ```
    parallel --eta -j 4 'metaphlan2.py {} example_strainphlan2_out/{/.}_profile.txt \
                  --bowtie2out example_strainphlan2_out/{/.}_bowtie2.txt \
                  --samout example_strainphlan2_out/{/.}.sam.bz2 \
                  --input_type fastq' ::: cat_reads/*fastq
    ```

* You need to run ```class(bovatus_tree)``` and ```class(bovatus_gg)``` to answer this question. ```bovatus_tree``` is a "phylo" object which is widely used tree class used by several R packages. In contrast, ```bovatus_gg``` is a more specialized object that returns these 3 classes: "ggtree" "gg"     "ggplot".

* Your plotted tree should look like this:

[[images/CBW_2018/b_ovatus_ggtree.png]]  

Since the Crohn's disease and control patients are not clustering separately we do not have support for our hypothesis!
