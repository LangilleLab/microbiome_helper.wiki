# General functional annotation using MMSeqs and HUMAnN in the Unix command line

# AMR annotation of reads using CARD RGI in the Unix command line

```
conda activate rgi
```

If time - load database:
```
mkdir card_data
cd card_data
wget https://card.mcmaster.ca/latest/data
tar -xvf data ./card.json
rgi load --card_json ./card.json --local
rgi database --version --local
#3.2.9
rgi clean --local
wget -O wildcard_data.tar.bz2 https://card.mcmaster.ca/latest/variants
mkdir -p wildcard
tar -xjf wildcard_data.tar.bz2 -C wildcard
gunzip wildcard/*.gz
rgi card_annotation -i localDB/card.json > card_annotation.log 2>&1
rgi wildcard_annotation -i wildcard --card_json localDB/card.json -v v3.2.9 > wildcard_annotation.log 2>&1
rgi load \
  --card_json localDB/card.json \
  --debug --local \
  --card_annotation card_database_v3.2.9.fasta \
  --wildcard_annotation wildcard_database_vv3.2.9.fasta \
  --wildcard_index wildcard/index-for-model-sequences.txt \
  --wildcard_version 3.2.9 \
  --amr_kmers wildcard/all_amr_61mers.txt \
  --kmer_database wildcard/61_kmer_db.json \
  --kmer_size 61
```

Run with samples:
```
mkdir card_out
parallel -j 1 --link 'rgi bwt --read_one {1} --read_two {2} --aligner bowtie2 --output_file /home/robyn/workshops/CBW_2024/card_out/{1/.}_CARD --threads 12 --local --clean' \
 ::: /home/robyn/workshops/CBW_2024/raw_data/*_R1_subsampled.fastq.gz ::: /home/robyn/workshops/CBW_2024/raw_data//*_R2_subsampled.fastq.gz
 
 cd ..
 cd card_out
 less HSMA33J3_R1_subsampled.fastq_CARD.allele_mapping_data.txt
 less HSM6XRQY_R1_subsampled.fastq_CARD.overall_mapping_stats.txt
 less HSM7J4QT_R1_subsampled.fastq_CARD.reference_mapping_stats.txt
 less HSM7J4QT_R1_subsampled.fastq_CARD.gene_mapping_data.txt
 mkdir gene_mapping
 mv *gene_mapping_data* gene_mapping/
 mkdir other_read_files
 mv *subsampled* other_read_files
```
See some details about these output files [here](https://github.com/arpcard/rgi/blob/master/docs/rgi_bwt.rst#rgi-bwt-tab-delimited-output-details)

# Visualization of functions stratified by taxonomy using JarrVis in R






# Bonus: Apply RGI to contigs from MAGs

```
mkdir card_out/
cd card_data
rgi main -i /home/robyn/workshops/CBW_2024/MAG_fasta/HMP2_MAG_00001-contigs.fa \
          -o /home/robyn/workshops/CBW_2024/card_out/HMP2_MAG_00001-contigs-card -t contig \
          -a DIAMOND -n 12 --include_loose --local --clean

parallel -j 1 'rgi main -i {} -o /home/robyn/workshops/CBW_2024/card_out/{/.} -t contig -a DIAMOND -n 12 --include_loose --local --clean' ::: /home/robyn/workshops/CBW_2024/MAG_fasta/*
```
See details about the output [here](https://github.com/arpcard/rgi/blob/master/docs/rgi_main.rst#rgi-main-tab-delimited-output-details)

Now make heatmaps of these;
```
rgi heatmap --input card_out/ --output card_heatmap
#Output file card_heatmap-4: Yellow represents a perfect hit, teal represents a strict hit, purple represents no hit.
```