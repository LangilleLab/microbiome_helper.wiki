```
parallel --eta --link --jobs 4 --noswap \
  'cutadapt \
    --pair-filter any \
    --no-indels \
    --discard-untrimmed \
    -g ACGCGHNRAACCTTACC \
    -G ACGGGCRGTGWGTRCAA \
    -o primer_trimmed_fastqs/{1/.}.gz \
    -p primer_trimmed_fastqs/{2/.}.gz \
    {1} {2} \
    > primer_trimmed_fastqs/{1/.}_cutadapt_log.txt' \
  ::: fastq/*_R1_*.fastq.gz ::: fastq/*_R2_*.fastq.gz
```

```
python /home/gavin/github_repos/microbiome_helper/parse_cutadapt_logs.py \
       -i primer_trimmed_fastqs/*log.txt
```

```
mkdir primer_trimmed_fastqc_out
fastqc -t 4 primer_trimmed_fastqs/*fastq.gz -o primer_trimmed_fastqc_out/
```

```
Rscript /home/gavin/github_repos/microbiome_helper/dada2_filter.R \
        -f primer_trimmed_fastqs --truncLen 270,210 --maxN 0 \
        --maxEE 3,7 --truncQ 2 --threads 4 --f_match _R1_.*fastq.gz \
        --r_match _R2_.*fastq.gz --verbose &> dada2_filter_log.txt
```

```
Rscript /home/gavin/github_repos/microbiome_helper/dada2_inference.R \
        -f filtered_fastqs/ --seed 4124 -t 4 --verbose &> dada2_inference_log.txt \
        --plot_errors
```

```
Rscript /home/gavin/github_repos/microbiome_helper/dada2_chimera_taxa.R -i seqtab.rds \
        -r /scratch/db/dada2_ref_db/rdp_train_set_16.fa.gz \
        -s /scratch/db/dada2_ref_db/rdp_species_assignment_16.fa.gz \
        -t 4 --verbose &> dada2_chimera_taxa_log.txt
```

```
Rscript /home/gavin/github_repos/microbiome_helper/merge_logfiles.R \
        -i cutadapt_log.txt,dada2_filter_read_counts.txt,dada2_inferred_read_counts.txt,dada2_nonchimera_counts.txt \
        -n cutadapt,filter,infer,chimera
```

```
Rscript /home/gavin/github_repos/microbiome_helper/convert_dada2_out.R -i \
         seqtab_final.rds -b seqtab.biom -f seqtab.fasta --taxa_in tax_final.rds
```

```
biom add-metadata -i seqtab.biom -o seqtab_tax.biom --observation-metadata-fp \ 
        taxa_metadata.txt --observation-header OTUID,taxonomy --sc-separated taxonomy
```

```
biom_to_stamp.py -m taxonomy seqtab_tax.biom > seqtab_tax.spf
```