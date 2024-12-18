**Authors:** Robyn Wright<br>
**Modifications by:** NA <br>

## Introduction

## Requirements

* Fasta file containing multiple representatives of a gene of interest
* Reads or contigs that have already been quality controlled or genomes of interest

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

