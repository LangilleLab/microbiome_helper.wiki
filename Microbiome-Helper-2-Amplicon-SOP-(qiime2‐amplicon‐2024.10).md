# 1. First steps

## 1.1 Activate QIIME2 environment

## 1.2 Set number of cores

## 1.3 Inspect read quality

## 1.4 Format metadata table

Note that this can be skipped if not using

# 2. Import, trim primers and denoise

Here you should pick just one option!!

## 2.1 Illumina import, trim primers and denoise

Note to remember to add something at the end that copies objects as e.g. "denoised representative sequences" so that the rest of the pipeline can be the same for both. 

<details>
  <summary><b>Illumina processing steps</b></summary>

  ## 2.1.1 Import FASTQs as QIIME 2 artifact

  ## 2.1.2 Summarize Summarize raw FASTQs

  ## 2.1.3 Trim primers with cutadapt

  ### 16S V4/V5 universal

  ### 16S V6/V8 bacteria-specific

  ### 16S V6/V8 archaea-specific

  ### 18S V4

  ### ITS2

  ### Other

  ## 2.1.4 Summarize trimmed FASTQs

  ## 2.1.5 Denoise with Deblur (recommended)

  ### Join paired-end reads

  ### Filter out low-quality reads

  ### Running deblur

  ### Summarizing deblur output

  ### Copy denoised output to be same as from DADA2 below

</details>

### 2.1 PacBio import and denoise

<details>
  <summary><b>PacBio processing steps</b></summary>

  ## 2.1.1 Import FASTQs as QIIME 2 artifact

  ## 2.1.2 Summarize raw FASTQs

  ## 2.1.3 Denoise with DADA2 (recommended)

  ### 16S bacteria-specific

  ### 16S archaea-specific

  ### 18S

  ### ITS

  ## 2.1.4 Summarizing deblur output

  ## 2.1.5 Copy denoised output to be same as from Deblur

</details>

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

## Other resources

Links to next tutorials including whole analysis workflow and basic visualisation and statistics in QIIME2