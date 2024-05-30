# Module 4: Advanced microbiome statistics

This tutorial is part of the 2024 Canadian Bioinformatics Workshops [Advanced Microbiome Analysis](https://github.com/LangilleLab/microbiome_helper/wiki/CBW-workshop-2024-advanced) (St John's, NL, May 29-30).

Author: <a href="benfisher@dal.ca">Ben Fisher</a></p> for 




## Overview

While we use specific tests for the following tutorial, they will not be applicable across all types of data. This tutorial aims to help you understand why these tests are chosen, as it is important to understand the meaning of the statistical tests you run, and demonstrate a rough framework with which you can conduct your own analyses. This will not be a definitive guide to statistics and machine learning in the microbial ecology field, however it should serve as a good starting point to inform your future endeavors.

# Statistics for Microbial Diversity

We have seen previously how to use different methods of visualizing diversity in microbiome analyses. Visualizations are an important tool in presenting our findings, however to quantitatively evaluate the differences we observe, we must employ statistics. The following will be an introduction to statistical tests that may be used following measures of alpha and beta diversity in microbiome samples.

To begin, import the following packages, ideally by creating an R Markdown Document and pasting the following in the setup chunk:

```
knitr::opts_chunk$set(echo = TRUE)
library(phyloseq)




```

# Alpha Diversity

As you may recall, alpha diversity evaluates the different types of taxa in a given sample and may consider parameters such as but not limited to  richness, evenness, or a combination of both. We will begin by importing our data. Instead of beginning from the `.biom` file as in Module 1, we have provided an RDS (R Data Serialization) file. Once this is imported, you will have a phyloseq object that has already been formatted and rarefied, so you can go straight to diversity.

```
data<-readRDS("~/CourseData/MIC_data/AMB_data/amb_module4/bacteria.Rds")
```

Now that the data is imported, you should see that it is a "Formal class phyloseq" object in the environment. Similar to before, we will visualize the alpha diversity plots to see whether it _looks_ like there are differences between our groups.

## Alpha Diversity for Two Groups

```
plot_richness(physeq = data, x="high_dysbiosis", color = "high_dysbiosis", measures = c("Observed", "Chao1", "Shannon")) + geom_boxplot() +theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))
```

If you would like to substitute some different diversity metrics in this command, go right ahead! Some of the supported measures are: `"Observed", "Chao1", "ACE", "Shannon", "Simpson", "InvSimpson", "Fisher"`. Just know that if you want to do statistics for these measures, you will need to change some of the code in the following section.

Just by visual inspection, we can see that there is not much separation in all three of our boxplots between our `diagnosis` groups. However, to be sure, we should conduct a statistical test.

The Mann-Whitney U Test, also called Wilcoxon Rank Sum Test, is a non-parametric statistical test that is used to compare two groups, as we have here in our dataset. Being a non-parametric test, it does not assume normalcy in our data. The test assesses if the two groups are from the same population, i.e. whether they are equal. You can think of it as an extension of the unpaired Student's t-test, which does assume that the data follows a normal distribution. 

First, calculate the alpha diversity of our groups using the metrics we visualized above:

```
alpha_div<-estimate_richness(data, measures = c("Observed","Chao1","Shannon"))
```

If you use `View()` to inspect the `alpha_div` object, you will see a data frame with 10 rows and 5 columns that looks similar to the following:


	
| | Observed | Chao1 | se.chao1 | Shannon |
| --- | --- | --- | --- | --- |
| CSM79HR8_bracken_species | 88 | 91.27273 | 3.0864882 | 2.154705 |
| CSM7KOMH_bracken_species | 46 | 50.66667 | 4.4888950 | 1.396005 |
| HSM6XRQY_bracken_species | 62 | 65.11111 | 3.1004887 | 1.970721 |
| ... | ... | ... | ... | ... |

Each of the columns corresponds to the alpha diversity metric for each of the samples in our dataset. Chao1 also produces an `se.chao1` output column, but this is not necessary for the next steps. Remember, these are the numbers which are used "behind the scenes" to create the boxplot that was previously generated

We can conduct a Mann-Whitney U test on each of our alpha diversity metrics separately. We want to do this by comparing the `diagnosis` groups which our samples belong to, so we must append those groups to our `alpha_diversity` table using our sample metadata (contained in the phyloseq object):

```
alpha_div$diagnosis<-as.factor(data@sam_data$diagnosis)
```

Then, we can do our Mann-Whitney U test for each of the output columns in `alpha_diversity` that we are interested in:

```
mwu_observed<-wilcox.test(Observed ~ diagnosis, data = alpha_div)
mwu_chao1<-wilcox.test(Chao1 ~ diagnosis, data = alpha_div)
mwu_shannon<-wilcox.test(Shannon ~ diagnosis, data = alpha_div)
```

Now, we can view each of the test results separately by just executing the list names in our console (i.e. by typing `mwu_observed` and pressing **`enter`**. Or, we can summarize the results for viewing simplicity. There are several ways to do this, but one quick method is by doing the following:

```
mwu_summary<-cbind(mwu_observed,mwu_chao1,mwu_shannon)
```

If you view the `mwu_summary` list, you will see that although it is not a perfect solution, we can see the p-values for each of the Mann-Whitney U tests that we ran for our chosen alpha diversity metrics. 

**Question #** Think back to the boxplots. Are the results of our statistical tests expected?

## Alpha Diversity for Three or More Groups

Often, we may want to compare more than two groups. Since the Mann-Whiteny U test is similar to the unpaired t-test, it is only designed for making comparisons between two populations. If we want to go beyond this, we have to use a different test. Instead, we are going to employ the Kruskall-Wallis test, which is a further extension of the Mann-Whiteny U test for three or more groups. Again, we want to find out if the sample groups are representative of different populations, and therefore different from each other. Fortunately, we can apply a similar methodology to before with some additions.

First, to generate our three groups from the existing data, use the following command to create a vector which we coerce to the factor class, then append as a new column to the sample metadata. This assigns the groups in a specific order for the purposes of this tutorial:

```
group<-as.factor(c(3, 2, 2, 1, 3, 1, 3, 2, 1, 3))
data@sam_data$group <- group
```

And again, we should visualize our data. We will use the same alpha diversity boxplots as before, instead with the `group` variable as our factor. **If you run this command without changing something, it will not work. Use the error message to find the problem and fix it!**


```
plot_richness(physeq = data, x="group", color = "gruop", measures = c("Observed", "Chao1", "Shannon")) + geom_boxplot() +theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))
```
