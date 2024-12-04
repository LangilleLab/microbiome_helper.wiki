## Initial points

## Requirements

## 1. First steps

### 1.1 Activate QIIME 2 conda environment

### 1.2 Format metadata file

Note that this can be skipped if not using

### 1.3 Set number of cores

### 1.4 Inspect read quality

### 1.5 Import FASTQs as QIIME 2 artifact

### 1.6 Trim primers with cutadapt

#### 16S V4/V5 universal

#### 16S V6/V8 bacteria-specific

#### 16S V6/V8 archaea-specific

#### 18S V4

#### ITS2

#### Other

### 1.7 Summarize trimmed FASTQs

## 2. Denoising the reads into amplicon sequence variants

### Deblur (recommended)

#### Join paired-end reads

#### Filter out low-quality reads

#### Running deblur

#### Summarizing deblur output

### 2.1 DADA2 (alternative)

## 3. Assign taxonomy to ASVs

### 3.1 Build or acquire taxonomic classifier

#### 16S Greengenes2 (recommended)

#### 16S/18S SILVA v138

#### 16S HOMD

#### 16S GTDB

#### ITS2 

#### Building your own classifier

### 3.2 Run taxonomic classification

### 3.3 Assess subset of taxonomic assignments with BLAST

## 4. Filtering resultant table

### 4.1 Filter out rare ASVs

### 4.2 Filter out contaminant and unclassified ASVs

### 4.3 Exclude low-depth samples

### 4.4 Subset and summarize filtered table

## 5. Build tree

### 5.1 Run SEPP (16S)

Greengenes2 tree? SILVA tree?

### ITS2 or others

Is the best option still to build a de novo tree?
If so, alignment probably wants to be using ssu-align, if possible - it should do a better job than mafft

## 6. Exporting the final abundance, profile and sequence files

## 7. Visualisation and basic statistics with QIIME2

Note that we recommend using our other tutorial for this, but this will give a quick overview. 

### 7.1 Generate rarefaction curves

### 7.2 Generate stacked barchart of taxa relative abundances

### 7.3 Calculating diversity metrics and generating ordination plots

### 7.4 Identifying differentially abundant taxa with ANCOM

## Other resources

Links to next tutorials

