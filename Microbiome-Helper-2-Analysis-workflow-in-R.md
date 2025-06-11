**Authors:** Robyn Wright<br>
**Modifications by:** NA <br>
**Based on initial versions by:** Robyn Wright and Ben Fisher for previous workshops

> **Please note: We think that everything here should work, but we are still testing/developing this so use with caution :)**

## Introduction

Here we are aiming to give some examples for a typical analysis workflow that we would carry out. Often, members of the Langille lab will use several different methods for analysing and plotting data, so this is not completely comprehensive, but should offer some examples of the types of analyses that can be performed and is hopefully a good starting point for many people. 

The initial importing steps may differ depending on what kind of data you are looking at, but many of the analyses will be similar regardless. 

## Getting started in RStudio

You can choose to run RStudio locally on your own computer, or on something like RStudio server. If you are using an AWS server then this is already installed, and it is already installed on many servers. 

If you are using an AWS server then you will need to set a password: `sudo passwd ubuntu` - enter your new password when prompted.

You can then go to `http://##.##.###.##:8080/` - you'll need to switch out the # for your public IPv4 address.

We are using several different packages, which can be installed using the following commands:
```
BiocManager::install(version = "3.21")
BiocManager::install("phyloseq")
library("devtools")
install_github("biobakery/maaslin3")
BiocManager::install("microbiome")
BiocManager::install("ALDEx2")
install.packages("tidyverse")
install.packages('vegan',
    repos = c('https://vegandevs.r-universe.dev','https://cloud.r-project.org'))
install_github("statdivlab/radEmu")
install.packages("randomcoloR")
```

You could choose to run these things in the RStudio Console, but what I like to do is use an [RStudio notebook](https://rmarkdown.rstudio.com/lesson-10.html) - this allows me to keep track of all of the code that I have run, and produce an output at the end. If you'd like to use an RStudio notebook, then simply go to File > New File > R Notebook. Read through the brief instructions and try running it!

After you've familiarised yourself a little, you can choose a new title at the top, and then delete the rest. I would then make a new "Chunk" for each of the code chunks that I have below (click on the green C and choose "R"). You can make notes outside of these chunks if you like.

> If you use the R notebook and make chunks, you'll also need to run the chunks! You can do that by clicking the green play button on the top right hand corner of each chunk, or by holding `Command`+`Shift`+`Enter`. You can run a single line by pressing `Command`+`Enter`. 

> If you are running the code straight in the R console then you will only need to press `Enter` to run it, the same as you will have done in the Terminal.  

## Load required packages and setup

Load the packages:
```
library(phyloseq)
library(maaslin3)
library(ALDEx2)
library(ggplot2)
library(tidyr)
library(stringr)
library(vegan)
library(stats)
library(radEmu)
library(randomcoloR)
```

Set the directory that we'll be working from:
```
setwd('~/robyn/arctic_ocean_pacbio/')
```

## Explaining variables, strings, etc.

## Importing data

```
asv_table <- read.csv("denoised_output_exported/feature-table_w_tax.txt", sep='\t', skip=1, header=T)
asv_table_num = data.matrix(asv_table[,2:19]) #convert the ASV table to a numeric matrix. Note that if you didn't use 16S, you might need to change this "11" to make sure that you don't cut off any samples. It should be the number of samples + 1. Have a look at the asv_table object in the upper right corner!
rownames(asv_table_num) = asv_table[,1] #give the matrix row names
ASV = otu_table(asv_table_num, taxa_are_rows = TRUE) #convert asv_table_num to an otu_table
```

```
taxonomy <- data.frame(asv_table[,"taxonomy"])
rownames(taxonomy) <- asv_table[,1]
colnames(taxonomy) = c("taxonomy")
taxonomy_split <- separate(data = taxonomy, col = taxonomy, into = c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"), sep = "\\; ") #separate the taxonomy table so each phylogenetic level is its own column. Note that if you are using 18S then you might need to separate this differently!
TAX = tax_table(taxonomy_split) #convert taxonomy_split to a tax_table
taxa_names(TAX) <- rownames(taxonomy_split) #add names to TAX/the tax_table
```

```
metadata <- read.csv("arctic_study_metadata.txt", sep='\t')
samples = data.frame(metadata[,c(3,4,5,6,7)], stringsAsFactors = FALSE) #convert this to a data frame - again, if you didn't use the 16S data, you have some extra variables here that you will need to include, rather than only column 2, you may need another, too. 
rownames(samples) = metadata[,1] #add the sample names as row names
samples[, c(2,4,5)] <- sapply(samples[, c(2,4,5)], as.numeric) #convert numeric columns to numeric
SAMPLE = sample_data(samples) #convert samples to a sample_data
```

```
phy_tree <- read_tree("denoised_output_exported/tree.nwk")
```

```
physeq = phyloseq(ASV, TAX, phy_tree, SAMPLE) #combine these all to make a phyloseq object
physeq #print this out to see what a phyloseq object looks like
```

## Look at rarefaction curves and remove low abundance taxa and samples

```
sample_sums(physeq)
print(c("Minimum sample size:",min(sample_sums(physeq)), "Maximum sample size:", max(sample_sums(physeq))))
```

```
rarecurve(as.data.frame(t(otu_table(physeq))), step=50,cex=0.5,label=TRUE)
```

```
length(taxa_sums(physeq))
print(c("Minimum reads:",min(taxa_sums(physeq)), "Maximum reads:", max(taxa_sums(physeq))))
taxa_sums(physeq)
```

```
physeq <- prune_taxa(taxa_sums(physeq)>=100,physeq)
physeq
```

```
rarecurve(as.data.frame(t(otu_table(physeq))), step=50,cex=0.5,label=TRUE)
```

```
physeq <- prune_samples(sample_sums(physeq)>=3000, physeq)
```

```
rarecurve(as.data.frame(t(otu_table(physeq))), step=50,cex=0.5,label=TRUE)
```

```
set.seed(711)
rarefied_physeq<-rarefy_even_depth(physeq, rngseed = FALSE, sample.size = min(sample_sums(physeq)), trimOTUs = TRUE)
```

```
sample_sums(rarefied_physeq)
```

```
relabun_physeq <- transform_sample_counts(physeq, function(x) x*100 / sum(x))
```

## Alpha and beta diversity

```
plot_richness(physeq = rarefied_physeq, color = "Depth", measures = c("Observed", "Shannon", "Fisher", "Simpson")) + geom_boxplot() +theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))
```

```
distance <- phyloseq::distance(relabun_physeq, method="bray", weighted=F)
ads = adonis2(distance ~ sample_data(relabun_physeq)$Depth + sample_data(relabun_physeq)$geographic_location_.latitude. + sample_data(relabun_physeq)$geographic_location_.longitude., by="margin", parallel=12)
ads
```

```{r}
distance <- phyloseq::distance(relabun_physeq, method="unifrac", weighted=T)
ads = adonis2(distance ~ sample_data(relabun_physeq)$Depth + sample_data(relabun_physeq)$geographic_location_.latitude. + sample_data(relabun_physeq)$geographic_location_.longitude., by="margin", parallel=12)
ads
```

```
ordination<-ordinate(relabun_physeq, "PCoA", "bray")
plot_ordination(relabun_physeq, ordination, color = "geographic_location_.longitude.") +
  geom_point(size=10, alpha=0.1) + geom_point(size=5) + stat_ellipse(type = "t", linetype = 2) + theme(text = element_text(size = 20)) +  ggtitle("Beta Diversity", subtitle = "Bray-Curtis dissimilarity")
```

```
ordination<-ordinate(relabun_physeq, "PCoA", "wunifrac")
plot_ordination(relabun_physeq, ordination, color = "geographic_location_.longitude.") +
  geom_point(size=10, alpha=0.1) + geom_point(size=5) + stat_ellipse(type = "t", linetype = 2) + theme(text = element_text(size = 20)) +  ggtitle("Beta Diversity", subtitle = "Weighted UniFrac distance")
```


## Stacked bar plots

```
relabun_physeq_top<-prune_taxa(names(sort(taxa_sums(relabun_physeq),decreasing=TRUE)[1:20]), relabun_physeq)

plot_bar(relabun_physeq_top, fill="ta7") + facet_wrap(c(~geographic_location_.longitude., ~Depth), scales="free_x", nrow=1) + theme(legend.text=element_text(size=5), legend.key.size = unit(0.3, "cm")) + guides(fill=guide_legend(ncol=1))
```

```
#if you take a look at the taxonomy table within our phyloseq object, you should see that the phylum level is now called "ta2"
tax_table(relabun_physeq)

#so ta2 is what we'll use here to group everything at that rank
ps.phylum = tax_glom(relabun_physeq, taxrank="ta2", NArm=FALSE)

#have a look at this
print(ps.phylum)

#you can see that now there's only ten taxa, so we'll get a colour palette that has 10 unique colours
palette = distinctColorPalette(10)

#now we'll make the bar plot
plot_bar(ps.phylum, fill="ta2") + facet_wrap(c(~geographic_location_.longitude., ~Depth), scales="free_x", nrow=1) + theme(legend.text=element_text(size=5), legend.key.size = unit(0.3, "cm")) + guides(fill=guide_legend(ncol=1)) + scale_fill_manual(values=palette)
#you can see here that first we're plotting the barplot, and then we're adding some other options - we're telling it how to make the legend, and also which colours to use for plotting
```

```
plot_bar(ps.phylum, fill="ta2") + facet_wrap(c(~geographic_location_.longitude.), scales="free_x", nrow=1) + theme(legend.text=element_text(size=5), legend.key.size = unit(0.3, "cm")) + guides(fill=guide_legend(ncol=1)) + scale_fill_manual(values=palette)
```

```
ps.genus = tax_glom(relabun_physeq, taxrank="ta6", NArm=FALSE)
ps.genus_top<-prune_taxa(names(sort(taxa_sums(ps.genus),decreasing=TRUE)[1:20]), ps.genus)

#you can see that now there's only ten taxa, so we'll get a colour palette that has 10 unique colours
palette = distinctColorPalette(20)

#now we'll make the bar plot
plot_bar(ps.genus_top, fill="ta6") + facet_wrap(c(~geographic_location_.longitude., ~Depth), scales="free_x", nrow=1) + theme(legend.text=element_text(size=5), legend.key.size = unit(0.3, "cm")) + guides(fill=guide_legend(ncol=1)) + scale_fill_manual(values=palette)
#you can see here that first we're plotting the barplot, and then we're adding some other options - we're telling it how to make the legend, and also which colours to use for plotting
```

```
plot_bar(ps.genus_top, fill="ta6") + facet_wrap(c(~geographic_location_.longitude.), scales="free_x", nrow=1) + theme(legend.text=element_text(size=5), legend.key.size = unit(0.3, "cm")) + guides(fill=guide_legend(ncol=1)) + scale_fill_manual(values=palette)
#more Pelagibacter at higher longitudes, more Synechococcus at lower
```

```
plot_bar(ps.genus_top, fill="ta6") + facet_wrap(c(~Depth), scales="free_x", nrow=1) + theme(legend.text=element_text(size=5), legend.key.size = unit(0.3, "cm")) + guides(fill=guide_legend(ncol=1)) + scale_fill_manual(values=palette)
#Luteilobacter at 300-320m, Roseibacillus at 1100, but also at lower - makes sense that longitude seems to have the bigger R2 value.
```

## Heatmaps

```
plot_heatmap(ps.genus_top, method = "PCoA", distance = "bray", low = "white", high = "red", na.value = "grey", sample.label="geographic_location_.longitude.", taxa.label="ta6")
```

## Heatmap/dendrogram

```
heatmap(otu_table(ps.genus_top), labRow = tax_table(ps.genus_top)[,"ta6"])
```

## Phylogenetic tree plots

```
plot_tree(ps.genus_top, nodelabf=nodeplotblank, color="geographic_location_.longitude.", label.tips = "ta6", ladderize="left", size="Abundance")
```

```
tree_fig <- plot_tree(ps.genus_top, nodelabf=nodeplotblank, color="geographic_location_.longitude.", label.tips = "ta6", ladderize="left", size="Abundance")

png(filename="tree_plot.png", width=40, height=20, units="cm", res=300)
plot(tree_fig)
dev.off()
```

```
ps.species = tax_glom(relabun_physeq, taxrank="ta7", NArm=FALSE)
rank.sum = tapply(taxa_sums(ps.species), tax_table(ps.species)[, "ta7"], sum, na.rm=TRUE)
top50 = names(sort(rank.sum, TRUE))[1:50]

#and then we'll reduce the phyloseq object to only have these top50 taxa
ps.species = prune_taxa((tax_table(ps.species)[, "ta7"] %in% top50), ps.species)

tree_fig <- plot_tree(ps.species, nodelabf=nodeplotblank, color="geographic_location_.longitude.", label.tips = "ta7", ladderize="left", size="Abundance")

png(filename="tree_plot_species.png", width=40, height=40, units="cm", res=300)
plot(tree_fig)
dev.off()
#you'll see a few blank labels here, so you can always change "ta7" to "ta6" so that you plot the genus name for each of the species, rather than the species name, to see what you have
```

## Differential abundance 

```
physeq_genus = tax_glom(physeq, taxrank="ta6")
all_tax = paste(tax_table(physeq_genus)[,2], tax_table(physeq_genus)[,3], tax_table(physeq_genus)[,4], tax_table(physeq_genus)[,5], tax_table(physeq_genus)[,6], sep=';')
taxa_names(physeq_genus) = all_tax
otu_table(physeq_genus)
sample_data(physeq_genus)$sample_sums <- sample_sums(physeq_genus)
sample_data(physeq_genus)$depth_group <- c('below_100', 'below_100', 'below_100', 'below_100', 'below_100', 'below_100', 'below_100', 'above_100', 'below_100', 'below_100', 'below_100', 'below_100', 'above_100', 'above_100')
sample_data(physeq_genus)$longitude_group <- c('above_10', 'below_10', 'above_10', 'above_10', 'above_10', 'above_10', 'above_10', 'above_10', 'below_10', 'below_10', 'below_10', 'below_10', 'below_10', 'above_10')
```

```
set.seed(345)
physeq_rare = rarefy_even_depth(physeq_genus, sample.size = min(sample_sums(physeq_genus)), replace = TRUE, trimOTUs = TRUE, verbose = TRUE)
#note that we did already do this, but we did it at the ASV level!
```

```
feat_table = data.frame(t(otu_table(physeq_rare)), check.rows=T, check.names=T, stringsAsFactors=T)
metadata = data.frame(sample_data(physeq_rare), stringsAsFactors = F)
```

### ALDEx

```
x <- aldex.clr(otu_table(physeq_genus), sample_data(physeq_genus)$longitude_group, mc.samples = 128, verbose=F, denom="all")
kw.test <- aldex.kw(x, useMC=2, verbose=FALSE)
write.csv(kw.test, "ALDEx2_taxa.csv")
```

```
shapiro.test(as.data.frame(otu_table(physeq_genus))$"M19_1_full")
physeq_genus_clr = microbiome::transform(physeq_genus, "clr")
shapiro.test(as.data.frame(otu_table(physeq_genus_clr))$"M19_1_full")
```

### MaAsLin

```
fit_out <- maaslin3(input_data = feat_table,
                    input_metadata = metadata,
                    output = 'maaslin3',
                    formula = '~ Depth + longitude_group + depth_group + sample_sums',
                    normalization = 'TSS',
                    transform = 'LOG',
                    augment = TRUE,
                    standardize = TRUE,
                    max_significance = 0.2,
                    median_comparison_abundance = TRUE,
                    median_comparison_prevalence = FALSE,
                    max_pngs = 100,
                    cores = 1,
                    save_models = TRUE)
```

### radEmu

```
physeq_genus_no_zero <- prune_taxa(taxa_sums(physeq_genus)>0,physeq_genus)

radEmu_fit <- emuFit(formula = ~ longitude_group + depth_group, 
                 Y = physeq_genus_no_zero, run_score_tests=FALSE) 

write.csv(radEmu_fit$coef, "radEmu_taxa.csv")
```

## Output R Notebook

The really nice thing about R notebooks is that you can save them as an HTML document so that anyone can see your figures as long as the code that you've used to generate them. When you'd like to do this, you can simply click on the dropdown menu next to the Preview button and click "Knit to HTML". This will be working for a little while because it needs to re-run all of the code, but it should pop up with an HTML document when it's done!

## Other things to be added at a later date

* Metagenomics taxonomic data
* Functional data (PICRUSt2 predictions or metagenomic annotations)
* Stratified data
* Fundamentals of adding plots together (e.g. ordering by taxa so that a heatmap will appear in the same order as the tree and can be linked?)
* Taxonomic contributions to function of interest
* Longitudinal analysis
* Combining taxonomic/functional visualisations with JarrVis
* ANCOM?