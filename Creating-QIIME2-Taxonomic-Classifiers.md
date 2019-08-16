We use the below commands when creating new QIIME2 taxonomic classifiers. These commands are simply based on this [QIIME2 tutorial](https://docs.qiime2.org/2019.7/tutorials/feature-classifier/) and are listed here for convenience.

First, the appropriate reference files need to be downloaded. For the QIIME2 2019.7 SOP we used the SILVA v132 99% 16S and 18S FASTAs and taxonomy files and the UNITE (02.02.2019) ITS database (with and without all eukaryotes) datafiles. We assume that these FASTAs and taxonomy files are in a folder called `raw_files`.

### Check taxonomy files

First check that there are no trailing whitespaces in your taxonomy files with (for example):

```
grep " $" raw_files/silva_132_99_16S_majority_taxonomy_7_levels_exported/taxonomy.tsv
```

If there are lines with trailing whitespaces these can cause downstream issues in QIIME 2 so be sure to remove them (for example):

```
sed -i 's/ $//g' raw_files/silva_132_99_16S_majority_taxonomy_7_levels_exported/taxonomy.tsv
```


### Importing files

All of the files then need to be imported as QIIME2 artifacts.

```
mkdir imported_files

# 16S:
qiime tools import --type 'FeatureData[Sequence]' \
    --input-path raw_files/silva_132_99_16S_exported/dna-sequences.fasta \
    --output-path imported_files/silva_132_99_16S.qza
    
    
qiime tools import --type 'FeatureData[Taxonomy]' \
  --input-path raw_files/silva_132_99_16S_majority_taxonomy_7_levels_exported/taxonomy.tsv \
  --output-path imported_files/silva_132_99_16S_majority_taxonomy_7_levels.qza

# 18S:
qiime tools import --type 'FeatureData[Sequence]' \
    --input-path raw_files/silva_132_99_18S_exported/dna-sequences.fasta \
    --output-path imported_files/silva_132_99_18S.qza
    
    
qiime tools import --type 'FeatureData[Taxonomy]' \
  --input-path raw_files/silva_132_99_18S_majority_taxonomy_7_levels_exported/taxonomy.tsv \
  --output-path imported_files/silva_132_99_18S_majority_taxonomy_7_levels.qza

# ITS:
qiime tools import --type 'FeatureData[Sequence]' \
    --input-path raw_files/sh_qiime_release_s_02.02.2019/sh_refs_qiime_ver8_99_s_02.02.2019.fasta \
    --output-path imported_files/sh_refs_qiime_ver8_99_s_02.02.2019_ITS.qza
    
qiime tools import --type 'FeatureData[Taxonomy]' --input-format HeaderlessTSVTaxonomyFormat \
    --input-path raw_files/sh_qiime_release_s_02.02.2019/sh_taxonomy_qiime_ver8_99_s_02.02.2019.txt \
    --output-path imported_files/sh_taxonomy_qiime_ver8_99_s_02.02.2019.qza

qiime tools import --type 'FeatureData[Sequence]' \
    --input-path raw_files/sh_qiime_release_s_all_02.02.2019/sh_refs_qiime_ver8_99_s_all_02.02.2019.fasta \
    --output-path imported_files/sh_refs_qiime_ver8_99_s_all_02.02.2019_ITS.qza
    
qiime tools import --type 'FeatureData[Taxonomy]' --input-format HeaderlessTSVTaxonomyFormat \
    --input-path raw_files/sh_qiime_release_s_all_02.02.2019/sh_taxonomy_qiime_ver8_99_s_all_02.02.2019.txt \
    --output-path imported_files/sh_taxonomy_qiime_ver8_99_s_all_02.02.2019.qza
```

### Extract amplified regions

We then need to extract the sequences for each primer pair of interest (this command is very long running for the 16S files). 

The below commands are used for slicing out the regions based on these primers:
```
# Bacteria-specific V6/V8 (B969F+BA1406R)
ACGCGHNRAACCTTACC   ACGGGCRGTGWGTRCAA

# Archaea-specific V6/V8 (A956F+A1401R)
TYAATYGGANTCAACRCC  CRGTGWGTRCAAGGRGCA

# "universal" V4/V5 (515F+926R)
GTGYCAGCMGCCGCGGTAA CCGYCAATTYMTTTRAGTTT

# cyano-specific V3/V4 (CYA359F+CYA781R)
GGGGAATYTTCCGCAATGGG    GACTACWGGGGTATCTAATCCCWTT    

# 18S V4 (E572F+E1009R)
CYGCGGTAATTCCAGCTC  AYGGTATCTRATCRTCTTYG

# ITS (ITS86F+ITS4R)
GTGAATCATCGAATCTTTGAA   TCCTCCGCTTATTGATATGC
```

Note the `&` after each command which is added so that these commands can be run in the background. Make sure these commands actually finish before moving to the next step! Also note that the reverse ITS primer is not actually in the UNITE database and that there is some talk that using this approach reduces accuracy for the ITS region so this step is omitted for the ITS primers and we retain the full region for taxonomic classification of ITS data.

```
mkdir extracted_reads

qiime feature-classifier extract-reads --i-sequences imported_files/silva_132_99_16S.qza \
  --p-f-primer ACGCGHNRAACCTTACC --p-r-primer ACGGGCRGTGWGTRCAA \
  --o-reads extracted_reads/silva_132_99_16S_V6.V8_B969F_BA1406R.qza &

qiime feature-classifier extract-reads --i-sequences imported_files/silva_132_99_16S.qza \
  --p-f-primer TYAATYGGANTCAACRCC --p-r-primer CRGTGWGTRCAAGGRGCA \
  --o-reads extracted_reads/silva_132_99_16S_V6.V8_A956F_A1401R.qza &

qiime feature-classifier extract-reads --i-sequences imported_files/silva_132_99_16S.qza \
  --p-f-primer GTGYCAGCMGCCGCGGTAA --p-r-primer CCGYCAATTYMTTTRAGTTT \
  --o-reads extracted_reads/silva_132_99_16S_V4.V5_515F_926R.qza &

qiime feature-classifier extract-reads --i-sequences imported_files/silva_132_99_16S.qza \
  --p-f-primer GGGGAATYTTCCGCAATGGG --p-r-primer GACTACWGGGGTATCTAATCCCWTT \
  --o-reads extracted_reads/silva_132_99_16S_V3.V4_CYA359F_CYA781R.qza &

qiime feature-classifier extract-reads --i-sequences imported_files/silva_132_99_18S.qza \
  --p-f-primer CYGCGGTAATTCCAGCTC --p-r-primer AYGGTATCTRATCRTCTTYG \
  --o-reads extracted_reads/silva_132_99_18S_V4_E572F_E1009R.qza &
```

### Train Naive Bayes Classifiers

Lastly, we need to generate the classifiers themselves, which is performed with the below commands. We will generate a classifier on the entire 16S region as well although that typically is not used. Again note the `&` at the end of each command to enable them to be run in the background.

```
mkdir taxa_classifiers

qiime feature-classifier fit-classifier-naive-bayes \
  --i-reference-reads imported_files/silva_132_99_16S.qza \
  --i-reference-taxonomy imported_files/silva_132_99_16S_majority_taxonomy_7_levels.qza \
  --o-classifier taxa_classifiers/classifier_silva_132_99_16S.qza &

qiime feature-classifier fit-classifier-naive-bayes \
  --i-reference-reads extracted_reads/silva_132_99_16S_V6.V8_B969F_BA1406R.qza \
  --i-reference-taxonomy imported_files/silva_132_99_16S_majority_taxonomy_7_levels.qza \
  --o-classifier taxa_classifiers/classifier_silva_132_99_16S_V6.V8_B969F_BA1406R.qza &
  
  qiime feature-classifier fit-classifier-naive-bayes \
  --i-reference-reads extracted_reads/silva_132_99_16S_V6.V8_A956F_A1401R.qza \
  --i-reference-taxonomy imported_files/silva_132_99_16S_majority_taxonomy_7_levels.qza \
  --o-classifier taxa_classifiers/classifier_silva_132_99_16S_V6.V8_A956F_A1401R.qza &

qiime feature-classifier fit-classifier-naive-bayes \
  --i-reference-reads extracted_reads/silva_132_99_16S_V4.V5_515F_926R.qza \
  --i-reference-taxonomy imported_files/silva_132_99_16S_majority_taxonomy_7_levels.qza \
  --o-classifier taxa_classifiers/classifier_silva_132_99_16S_V4.V5_515F_926R.qza &

qiime feature-classifier fit-classifier-naive-bayes \
  --i-reference-reads extracted_reads/silva_132_99_18S_V4_E572F_E1009R.qza \
  --i-reference-taxonomy imported_files/silva_132_99_18S_majority_taxonomy_7_levels.qza \
  --o-classifier taxa_classifiers/classifier_silva_132_99_18S_V4_E572F_E1009R.qza &

qiime feature-classifier fit-classifier-naive-bayes \
  --i-reference-reads imported_files/sh_refs_qiime_ver8_99_s_02.02.2019_ITS.qza \
  --i-reference-taxonomy imported_files/sh_taxonomy_qiime_ver8_99_s_02.02.2019.qza \
  --o-classifier taxa_classifiers/classifier_sh_refs_qiime_ver8_99_s_02.02.2019_ITS.qza &

qiime feature-classifier fit-classifier-naive-bayes \
  --i-reference-reads imported_files/sh_refs_qiime_ver8_99_s_all_02.02.2019_ITS.qza \
  --i-reference-taxonomy imported_files/sh_taxonomy_qiime_ver8_99_s_all_02.02.2019.qza \
  --o-classifier taxa_classifiers/classifier_sh_refs_qiime_ver8_99_s_all_02.02.2019_ITS.qza &
```

Voila - your taxonomic classifiers are prepared!