These are the answers for the "Metagenomic Taxonomic and Functional Composition Tutorial" created for the 2018 microbiome data analysis Canadian Bioinformatics Workshop.

```
parallel --eta -j 4 'metaphlan2.py {} example_strainphlan2_out/{/.}_profile.txt \
              --bowtie2out example_strainphlan2_out/{/.}_bowtie2.txt \
              --samout example_strainphlan2_out/{/.}.sam.bz2 \
              --input_type fastq' ::: cat_reads/*fastq
```