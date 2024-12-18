**Authors:** Robyn Wright<br>
**Modifications by:** NA <br>

**Note: this page is still a work in progress**

## Introduction

These are the steps that we have used for identifying hit sequences for a single gene of interest and normalising the abundance of that gene using the abundance of genes that are known to appear as single copies in most genomes (YchF [COG0012], PheS [COG0016], ArgS [COG0018], SerS [COG0172], CysS [COG0215], LeuS [COG0495], ValS [COG0525], TsaD [COG0533], Ffh [COG0541], and FtsY [COG0552]; as used by [Delmont *et al.* 2018](https://www.nature.com/articles/s41564-018-0176-9)). We have used this for *e.g.* identifying genes in reads that are likely involved in plastic degradation by searching for similarity to genes that have been experimentally verified to be capable of these functions. For most use cases, we recommend annotating all reads using the same functional database (see our other workflows for this [here](https://github.com/LangilleLab/microbiome_helper/wiki/Home-%E2%80%90-Microbiome-Helper-2)), but this may be useful for users that are interested in a particular gene and want to be very confident in the matches for that gene that are obtained.

## Requirements

### Data needed

* Fasta file containing multiple representatives of a gene of interest
    * *If you do not already have your own list of representatives, you may wish to download them from somewhere like [UniProt](https://www.uniprot.org/)*
    * We have an example file here (example to be added!!) that you can try
* Reads or contigs that have already been quality controlled or genomes of interest

### Programs needed

Instructions for installing these packages will later be added to [this page](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Setting-up-environments-for-analysis).

* [Biopython](https://biopython.org/wiki/Packages)
* [Clustal Omega](http://www.clustal.org/omega/) (command line)
* [HMMER](http://hmmer.org/)
* [RAxML](https://cme.h-its.org/exelixis/web/software/raxml/)
* [EPA-ng](https://github.com/pierrebarbera/epa-ng)
* [GAPPA](https://github.com/lczech/gappa)
* [Castor](https://www.rdocumentation.org/packages/castor/versions/1.8.2)

### Scripts needed

* filter_hits.py

## 1. Creating the Hidden Markov Model with a gene of interest

### 1.1 Make Multiple Sequence Alignments using Clustal Omega

### 1.2 Build HMMs with HMMER (hmmbuild)

<details>
  <summary><h3>1.3 Optional: Make trees with gene of interest</h3></summary>

  #### 1.3.1 Build tree with RAxML

  #### 1.3.2 Optimise tree branch length and model parameters with RAxML

</details>

## 2. Get Single Copy Core Gene HMMs

### 2.1 Option for downloading these

<details>
  <summary><h3>2.2 Build SCG HMMs</h3></summary>

  #### 2.2.1 Get representative genomes

  #### 2.2.2 Get sequences matching SCG names from representative genomes

  #### 2.2.3 Make Multiple Sequence Alignments using Clustal Omega

  #### 2.2.4 Build HMMs with HMMER (hmmbuild)

</details>

## 3. Use HMM to search representative genomes

This section is not essential but probably will be important for determining appropriate thresholds for inclusion.

<details>
  <summary><h3>3.1 Optional: Search in genomes using HMMER (hmmsearch) with SCGs</h3></summary>

  This section is mainly necessary if you have made the SCG HMMs for yourself.

  #### 3.1.1 Run hmmsearch in genomes

  #### 3.1.2 Filter hits e-value < 10<sup>-25</sup> from output

  And check whether this is the expected number of hits per genome (i.e. we're expecting a median of 1 hit per genome)

</details>

### 3.2 Search in genomes using HMMER (hmmsearch) with gene of interest

### 3.3 Filter hits e-value < 10<sup>-25</sup> from output

### 3.4 Align hit sequences against reference sequences using Clustal Omega

### 3.5 Discard hit sequences that don't align well with reference

### 3.6 Insert hit sequences into reference tree with EPA-NG

Convert resulting files from jplace into newick using gappa

### 3.7 Get distances to the nearest reference tips in tree using castor

<details>
  <summary><h3>3.8 Optional: Visualise tree</h3></summary>

  Blah blah something something

</details>

## 4. Use HMM to search reads/contigs/genomes of interest

### 4.1 Run hmmsearch with SCGs

### 4.2 Filter SCG hits e-value < 10<sup>-25</sup> from output

### 4.3 Run hmmsearch with gene of interest

### 4.4 Filter gene of interest hits e-value < 10<sup>-25</sup> from output

### 4.5 Align hit sequences against reference sequences using Clustal Omega

### 4.6 Discard hit sequences that don't align well with reference

### 4.7 Insert hit sequences into reference tree with EPA-NG

Convert resulting files from jplace into newick using gappa

### 4.8 Get distances to the nearest reference tips in tree using castor

## 5. Normalise hits to gene of interest by SCG hits

