# PICRUSt2

## Get data from end of module 2

```
mkdir beginner_module4
cd beginner_module4/
cp -r /home/mn235942/workshops/2024_CBW/deblur_output/ .
cp -r /home/mn235942/workshops/2024_CBW/taxa/ .
cp /home/mn235942/workshops/2024_CBW/Blueberry_metadata_reduced.tsv .
```

## Filter and export files

```
conda activate qiime2-amplicon-2024.2

qiime feature-table filter-features \
  --i-table deblur_output/deblur_table_final.qza \
  --p-min-frequency 50 \
  --p-min-samples 2 \
  --o-filtered-table final_table_filtered.qza
  
qiime feature-table filter-seqs \
  --i-data deblur_output/representative_sequences.qza \
  --i-table final_table_filtered.qza \
  --o-filtered-data  representative_sequences_final_filtered.qza
  
qiime tools export \
  --input-path representative_sequences_final_filtered.qza \
  --output-path exports_filtered

qiime tools export \
  --input-path final_table_filtered.qza \
  --output-path exports_filtered
  
biom convert \
  -i exports_filtered/feature-table.biom \
  -o exports_filtered/feature-table.txt \
  --to-tsv 
  
qiime tools export \
  --input-path taxa/classification.qza \
  --output-path taxa
  
sed -i -e '1 s/Feature/#Feature/' -e '1 s/Taxon/taxonomy/' taxa/taxonomy.tsv
  
conda deactivate
```

## Run PICRUSt2

```
conda activate picrust2-workshop
picrust2_pipeline.py -s exports_filtered/dna-sequences.fasta -i exports_filtered/feature-table.biom -o picrust2_out_pipeline_filtered -p 12
```

# Differential abundance

## Read into Phyloseq

```
library(phyloseq)
library(Maaslin2)
library(ANCOMBC)
library(ALDEx2)
library(microbiome)
library(ggplot2)

folder = '/Users/robynwright/Dropbox/Langille_Lab_postdoc/CBW_2024/amplicon/'

asv_table <- read.csv(paste(folder, "exports_filtered/feature-table.txt", sep=""), sep='\t', skip=1, header=T)
asv_table_num = data.matrix(asv_table[,2:13]) #convert the ASV table to a numeric matric
rownames(asv_table_num) = asv_table[,1] #give the matrix row names
#asv_table = as.matrix(asv_table_num) #convert it to a matrix

taxonomy <- read.csv(paste(folder, "taxa/taxonomy.tsv", sep=""), sep='\t')
taxonomy_split <- separate(data = taxonomy, col = Taxon, into = c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"), sep = "\\; ") #separate the taxonomy table so each phylogenetic level is its own column
taxonomy_split <- taxonomy_split[,-c(1,9)] #remove the Feature.ID and Confidence columns from the taxonomy table
#taxonomy_split <- taxonomy_split[,-1] #remove the OTU ID column from the taxonomy table
rownames(taxonomy_split) <- taxonomy[,1] #and now give the taxonomy table the OTU IDs as row names

metadata <- read.csv(paste(folder, "Blueberry_metadata_reduced.tsv", sep=""), sep='\t')
samples = metadata[,2:3] #get the metadata columns
rownames(samples) = metadata[,1] #and add the sample names as row names
samples = data.frame(samples, stringsAsFactors = FALSE) #convert this to a data frame

ASV = otu_table(asv_table_num, taxa_are_rows = TRUE)
TAX = tax_table(taxonomy_split)
taxa_names(TAX) <- rownames(taxonomy_split)
SAMPLE = sample_data(samples)
physeq = phyloseq(ASV, TAX, SAMPLE)
physeq
physeq_genus = tax_glom(physeq, taxrank="ta6")
all_tax = paste(tax_table(physeq_genus)[,2], tax_table(physeq_genus)[,3], tax_table(physeq_genus)[,4], tax_table(physeq_genus)[,5], tax_table(physeq_genus)[,6], sep=';')
taxa_names(physeq_genus) = all_tax
otu_table(physeq_genus)
```

## MaAsLin2

```
#rarefy
physeq_rare = rarefy_even_depth(physeq_genus, sample.size = min(sample_sums(physeq_genus)), replace = TRUE, trimOTUs = TRUE, verbose = TRUE)

feat_table = data.frame(t(otu_table(physeq_rare)), check.rows=F, check.names=F, stringsAsFactors=F)
metadata = sample_data(physeq_rare)
results_all <- Maaslin2(feat_table, metadata, paste(folder, "MaAsLin2_out_taxa_Description_1", sep=""), transform = "AST", fixed_effects = c("Description_1"), reference=paste("Description_1", "Bulk", sep=','), standardize = FALSE, plot_heatmap = T, plot_scatter = T)
results_all <- Maaslin2(feat_table, metadata, paste(folder, "MaAsLin2_out_taxa_Description_3", sep=""), transform = "AST", fixed_effects = c("Description_3"), reference=paste("Description_3", "Forest", sep=','), standardize = FALSE, plot_heatmap = T, plot_scatter = T)
```

## ALDEx2

```
x <- aldex.clr(otu_table(physeq_genus), sample_data(physeq)$Description_1, mc.samples = 128, verbose=F, denom="all")
kw.test.d1 <- aldex.kw(x, useMC=4, verbose=FALSE)
write.csv(kw.test.d1, paste(folder, "ALDEx2_taxa_Description_1.csv", sep=""))

x <- aldex.clr(otu_table(physeq_genus), sample_data(physeq)$Description_3, mc.samples = 128, verbose=F, denom="all")
kw.test.d3 <- aldex.kw(x, useMC=4, verbose=FALSE)
write.csv(kw.test.d3, paste(folder, "ALDEx2_taxa_Description_3.csv", sep=""))
```

## ANCOM2

```
ancom_out = ancombc(phyloseq=physeq_genus, formula="Description_1+Description_3", alpha=0.1)
w = ancom_out$res$W
q = ancom_out$res$q_val
p = ancom_out$res$p_val
colnames(w) = c("Description_1 W", "Description_3 W")
colnames(q) = c("Description_1 q", "Description_3 q")
colnames(p) = c("Description_1 p", "Description_3 p")
a_out = merge(w, q, by = 'row.names')
rownames(a_out) = rownames(w)
a_out = a_out[,-1]
a_out = merge(a_out, p, by = 'row.names')
rownames(a_out) = rownames(w)
a_out = a_out[,-1]
write.csv(a_out, paste(folder, "ANCOM_taxa.csv", sep=""))
```

## Combine DA

Description_1:
```
maaslin = read.csv(paste(folder, "MaAsLin2_out_taxa_Description_1/significant_results.tsv", sep=""), sep="\t")
maaslin$feature = gsub("\\.", ";", maaslin$feature)
maaslin = maaslin[maaslin$qval <= 0.1, ]
aldex = read.csv(paste(folder, "ALDEx2_taxa_Description_1.csv", sep=""))
aldex = aldex[aldex$kw.eBH <= 0.1, ]
ancom = read.csv(paste(folder, "ANCOM_taxa.csv", sep=""))
ancom = ancom[ancom$Description_1.q <= 0.1, ]

taxa = c(maaslin$feature, ancom$X)
physeq_rare_d1 = prune_taxa(taxa, physeq_rare)
physeq_relabun_d1  = transform_sample_counts(physeq_rare_d1, function(x) (x / sum(x))*100 )
```

## Plot DA single taxon

```
microbiome::boxplot_abundance(physeq_relabun_d1, x='Description_1', y='p__Proteobacteria;c__Alphaproteobacteria;o__Acetobacterales;f__Acetobacteraceae;g__Acidisoma', line = NULL, violin = FALSE, na.rm = FALSE, show.points = TRUE) + ggtitle('p__Proteobacteria;c__Alphaproteobacteria;o__Acetobacterales;f__Acetobacteraceae;g__Acidisoma') + ylab('Relative abundance (%)')
?ggtitle
```

## Plot DA all taxa

```
for(i in 1:10) {
  print(microbiome::boxplot_abundance(physeq_relabun_d1, x='Description_1', y=taxa[i]) + ggtitle(str_replace(taxa[i], ';f__', '\nf__')) + ylab('Relative abundance (%)'))
  }
```

## See if you can repeat these steps for Description_3

## DA PICRUSt2

Now try to do the same with the PICRUSt2 file pathways_out/path_abun_unstrat.tsv.
Hint: You'll need to unzip the file first, and you won't need the "TAX" option.