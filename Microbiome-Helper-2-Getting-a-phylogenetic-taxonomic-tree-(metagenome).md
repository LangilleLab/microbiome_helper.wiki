**Authors:** Robyn Wright,<br>
**Modifications by:** NA <br>

> **Please note: We are still testing/developing this so use with caution :)**

## Introduction

While with marker gene analyses, we're often able to insert our reads into a phylogenetic tree (or build a phylogenetic tree *de novo*), the same isn't often the case with read-based metagenome analyses. 

One way around this is to use reference genomes (and phylogenetic trees) for the taxa that we have identified in our samples. We previously did this for [Figure 1 in this paper](https://microbiomejournal.biomedcentral.com/articles/10.1186/s40168-023-01662-3#Fig1). We did this by matching the NCBI taxonomy ID's from our Kraken2 classifications to the [GTDB](https://gtdb.ecogenomic.org/) bacterial and archaeal phylogenetic trees. This page will give instructions on doing this.

> Note that we recommend using these trees for visualisation purposes only as their accuracy will depend on the accuracy of your taxonomic assignments!

## Prerequisites

It is assumed that you have either already run our Kraken2/Bracken workflow or that you have either a list of: (1) NCBI taxonomy ID's, or (2) GTDB species/genomes.

## 1. Get GTDB files

```
wget https://data.ace.uq.edu.au/public/gtdb/data/releases/release226/226.0/ar53_r226.tree
wget https://data.ace.uq.edu.au/public/gtdb/data/releases/release226/226.0/bac120_r226.tree
wget https://data.ace.uq.edu.au/public/gtdb/data/releases/release226/226.0/ar53_metadata_r226.tsv.gz
wget https://data.ace.uq.edu.au/public/gtdb/data/releases/release226/226.0/bac120_metadata_r226.tsv.gz
```

Unzip:
```
gunzip *metadata_r226.tsv.gz
```

Activate environment with needed programs:
```
mamba activate get_tree
```

## 2. Filter taxa and save reduced trees

Please note: this is currently a work in progress. This code works for producing a reduced tree, but we plan to turn it into a script that will take some other options :)

```
python
import pandas as pd
from ete3 import Tree

df = pd.read_csv('bracken_out_merged/merged_output.species.bracken', index_col=0, header=0, sep='\t')
arc = pd.read_csv('ar53_metadata_r226.tsv', index_col=0, header=0, sep='\t')
bac = pd.read_csv('bac120_metadata_r226.tsv', index_col=0, header=0, sep='\t')
arc_tree = Tree('ar53_r226.tree', format=1, quoted_node_names=True)
bac_tree = Tree('bac120_r226.tree', format=1, quoted_node_names=True)

df['taxonomy_id'] = df['taxonomy_id'].map(str)

print(arc['gtdb_representative']) #f/t
print(arc['gtdb_taxonomy'])
print(arc['ncbi_species_taxid'])
print(arc['ncbi_refseq_category'])
print(arc['ncbi_assembly_level'])

arc = arc[arc['gtdb_representative'] == 't']
bac = bac[bac['gtdb_representative'] == 't']
arc['ncbi_species_taxid'] = arc['ncbi_species_taxid'].map(str)
bac['ncbi_species_taxid'] = bac['ncbi_species_taxid'].map(str)

df['gtdb_accession'] = ''
df['gtdb_taxonomy'] = ''
df['gtdb_domain'] = ''

bac_tree_genomes = []
arc_tree_genomes = []

for node in arc_tree.traverse("postorder"):
    if 'GB_' in node.name or 'RS_' in node.name:
        arc_tree_genomes.append(node.name)

for node in bac_tree.traverse("postorder"):
    if 'GB_' in node.name or 'RS_' in node.name:
        bac_tree_genomes.append(node.name)

arc = arc.loc[arc_tree_genomes, :]
bac = bac.loc[bac_tree_genomes, :]

arc = arc.drop_duplicates(subset='ncbi_species_taxid')
arc = arc.reset_index().set_index('ncbi_species_taxid')

bac = bac.drop_duplicates(subset='ncbi_species_taxid')
bac = bac.reset_index().set_index('ncbi_species_taxid')

keeping_bac = []
keeping_arc = []

for row in df.index.values:
    tid = df.loc[row, 'taxonomy_id']
    if tid in bac.index.values:
        df.loc[row, 'gtdb_accession'] = bac.loc[tid, 'accession']
        df.loc[row, 'gtdb_taxonomy'] = bac.loc[tid, 'gtdb_taxonomy']
        df.loc[row, 'gtdb_domain'] = 'Bacteria'
        keeping_bac.append(bac.loc[tid, 'accession'])
    elif tid in arc.index.values:
        df.loc[row, 'gtdb_accession'] = arc.loc[tid, 'accession']
        df.loc[row, 'gtdb_taxonomy'] = arc.loc[tid, 'gtdb_taxonomy']
        df.loc[row, 'gtdb_domain'] = 'Archaea'
        keeping_arc.append(arc.loc[tid, 'accession'])
 
print('Bacteria in tree:', len(keeping_bac), ', Archaea in tree:', len(keeping_arc), ', Total in tree:', len(keeping_bac)+len(keeping_arc), ', Started with:', df.shape[0])

original_df = df.copy(deep=True)
reduced_df = df.copy(deep=True)
reduced_df = reduced_df[reduced_df['gtdb_domain'] != '']

keeping = [col for col in reduced_df.columns if 'bracken_frac' in col]
fraction_remaining = pd.DataFrame(reduced_df.loc[:, keeping].sum(axis=0))
fraction_remaining = fraction_remaining.rename(columns={0:'Proportion of reads represented in trees'})

fraction_remaining.to_csv('Fraction_reads_remaining_in_GTDB_tree.tsv', sep='\t')
df.to_csv('bracken_out_merged/merged_output_in_GTDB_trees.species.bracken', sep='\t')

arc_tree.prune(keeping_arc)
bac_tree.prune(keeping_bac)

arc_tree.write(outfile='ar53_r226_bracken.tree', format=1)
bac_tree.write(outfile='bac120_r226_bracken.tree', format=1)
```