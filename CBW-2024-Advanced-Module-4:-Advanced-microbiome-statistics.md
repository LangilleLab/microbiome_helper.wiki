# Module 4: Advanced microbiome statistics

This tutorial is part of the 2024 Canadian Bioinformatics Workshops [Advanced Microbiome Analysis](https://github.com/LangilleLab/microbiome_helper/wiki/CBW-workshop-2024-advanced) (St John's, NL, May 29-30).

Author: <a href="benfisher@dal.ca">Ben Fisher</a></p>



## Overview

While we use specific tests for the following tutorial, they will not be applicable across all types of data. This tutorial aims to help you understand why these tests are chosen, as it is important to understand the meaning of the statistical tests you run, and demonstrate a rough framework with which you can conduct your own analyses. This will not be a definitive guide to statistics and machine learning in the microbial ecology field, however it should serve as a good starting point to inform your future endeavors.

# Statistics for Microbial Diversity

We have seen previously how to use different methods of visualizing diversity in microbiome analyses. Visualizations are an important tool in presenting our findings, however to quantitatively evaluate the differences we observe, we must employ statistics. The following will be an introduction to statistical tests that may be used following measures of alpha and beta diversity in microbiome samples.

To begin, import the following packages, ideally by creating an R Markdown Document and pasting the following in the setup chunk:

```
knitr::opts_chunk$set(echo = TRUE)
library(phyloseq)
library(vegan)
library(pairwiseAdonis)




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

First, calculate the alpha diversity of our groups with `estimate_richness()` using the metrics we visualized above:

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

**Question #:** What does the `cbind()` function do? Why would a similar function, `rbind()`, not work here?

If you view the `mwu_summary` list, you will see that although it is not a perfect solution, we can see the p-values for each of the Mann-Whitney U tests that we ran for our chosen alpha diversity metrics. 

**Question #** Think back to the boxplots. Are the results of our statistical tests expected?

## Alpha Diversity for Three or More Groups

Often, we may want to compare more than two groups. Since the Mann-Whiteny U test is similar to the unpaired t-test, it is only designed for making comparisons between two populations. If we want to go beyond this, we have to use a different test. Instead, we are going to employ the Kruskal-Wallis test, which is a further extension of the Mann-Whiteny U test for three or more groups. Again, we want to find out if the sample groups are representative of different populations, and therefore different from each other. Fortunately, we can apply a similar methodology to before with some additions.

First, to generate our three groups from the existing data, use the following command to create a vector which we coerce to the factor class, then append as a new column to the sample metadata. This assigns the groups in a specific order for the purposes of this tutorial:

```
group<-as.factor(c(3, 2, 2, 1, 3, 1, 3, 2, 1, 3))
data@sam_data$group <- group
```

And again, we should visualize our data. We will use the same alpha diversity boxplots as before, instead with the `group` variable as our factor. **If you run this command without changing something, it will not work. Use the error message to find the problem and fix it!**


```
plot_richness(physeq = data, x="group", color = "gruop", measures = c("Observed", "Chao1", "Shannon")) + geom_boxplot() +theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))
```

Once you have your plot, take a look at our data. Does it look like there are differences between the groups? To find out, we will again use the `estimate_richness()` function to create a dataframe for our statistical tests, then append the `group` factors to the result.


```
alpha_div<-estimate_richness(data, measures = c("Observed","Chao1","Shannon"))
alpha_div$group<-group
```

**Question #:** Ignoring the fact that we are appending `diagnosis` or `group` to our `alpha_div` dataframes, would this step produce the same dataframe that we generated for our Mann-Whitney U test? Look at the code to find out.

Now, we can conduct our Kruskal-Wallis tests. We will do this separately, and you can see the individual outputs as they are stored in our lists. We can also summarize the results quickly using the `cbind()` function, since our three output lists have the same columns.

```
kw_observed<-kruskal.test(Observed ~ group, data = alpha_div)
kw_chao1<-kruskal.test(Chao1 ~ group, data = alpha_div)
kw_shannon<-kruskal.test(Shannon ~ group, data = alpha_div)
kw_summary<-cbind(kw_observed,kw_chao1,kw_shannon)
```

Let's see what the summary says. Look at the p-values once you inspect the `kw_summary` dataframe with the `View()` command. You should see that the p-value is below 0.05 for all three diversity metrics in our summary table.

### Post-hoc Testing and Multiple Test Correction

What conclusions can we make about the three groups if the p-value is less than 0.05 for the Kruskal-Wallis test? We can only go so far as to say that there are differences between the groups. However, we don't know exactly _which_ groups are different. And, because we are comparing more than 2 groups, we must incorporate [multiple test correction](https://geneviatechnologies.com/blog/what-is-multiple-testing-correction/) as well. Because the Kruskal-Wallis test uses a rank-sum approach, it is appropriate to use a post-hoc test which preserves these ranks, such as Dunn's test (but an alternative could be the Conover-Iman test).

Instead of evaluating whether the groups are different, Dunn's test uses pairwise comparisons to evaluate which groups might be significantly different from each other. And, we will use the Benjamini–Hochberg multiple test correction method to mitigate the false-discovery rate that is inherent to a series of pairwise tests.

We will begin by conducting Dunn's test for each of the diversity metrics we are looking at:

```
d_observed<-dunn_test(data = alpha_div, Observed ~ group, p.adjust.method = "BH")
d_chao1<-dunn_test(data = alpha_div, Chao1 ~ group, p.adjust.method = "BH")
d_shannon<-dunn_test(data = alpha_div, Shannon ~ group, p.adjust.method = "BH")
```

And again, we can conveniently create a summary dataframe. Why might we be using `rbind()` instead of `cbind()` to do this?

```
dunn_summary<-rbind(d_observed, d_chao1, d_shannon)
```

Finally, we can inspect the `dunn_summary` table. Take note that there are p-values and adjusted p-values; we are interested in the adjusted p-values, because these have been corrected with the Benjamini–Hochberg method.

**Question #:** Which groups, if any, are significantly different from one another? Is this the same for more than one diversity metric?

**Question #:** Why do we not have to do a post-hoc test for the Mann-Whitney U test, but follow up our Kruskal-Wallis test with the Dunn test?

# Beta Diversity

Recall that beta diversity measures differences in composition between samples. 

**IF YOU ARE STARTING FROM THIS POINT AND HAVE NOT DONE THE ALPHA DIVERSITY STEP,** you need import and append the data first. Otherwise, skip this step.

```
data<-readRDS("~/CourseData/MIC_data/AMB_data/amb_module4/bacteria.Rds")
group<-as.factor(c(3, 2, 2, 1, 3, 1, 3, 2, 1, 3))
data@sam_data$group <- group
```

We will transform our absolute abundance data into relative abundance with the following function, which will normalize the entire sample to fraction of 1.

```
percentages <- transform_sample_counts(data, function(x) x*100 / sum(x))
```

## Beta Diversity with Two Groups

Next, we will create an ordination and plot it to first visualize the differences between our groups. This will look the same as the plot you generated in module 1.

```
ordination<-ordinate(physeq = percentages, method = "PCoA", distance = "bray")
plot_ordination(physeq = percentages, ordination = ordination, color="diagnosis")
```

Now, we can visually inspect our plot. From this, it is difficult to tell whether there is much separation between groups. Truthfully, visual inspection of beta diversity can be misleading, and groups that overlap a lot can be significantly different from each other. So, to do a statistical test, we must first create the matrix of bray-curtis dissimilarity between samples.

```
bray_dist<-distance(data, method = "bray")
```

Now that we have the raw data, we can do a permutational ANOVA (PERMANOVA) to see if there are significant differences. The PERMANOVA is used to analyze multivariate data that uses a dissimilarity metric. It is a consensus-based approach that uses the whole dataset and random subsets of the data to calculate a test statistic. In R, this can be done with the `adonis2()` function from the vegan package. PERMANOVA and Adonis tend to be used interchangeably to talk about the same test. To run our Adonis, use the following code:

```
adonis<-adonis2(bray_dist ~ sample_data(data)$diagnosis, permutations = 101)
```

Now, you can view the results of our test by inspecting the `adonis` object with the `View()` function or the environment browser. Are there significant differences between the groups?

**Question #:** If we were to find a significant difference, would we need to use a post-hoc test?


## Beta Diversity with Three or More Samples

Again, let's plot our visualization. We can use the same `ordination` that we created above, and just substitute `"group"` for the `colour` parameter in the following command. You will notice that the ordination of the points in space is the same, but the colors indicating our groups are different.

```
plot_ordination(physeq = percentages, ordination = ordination, color="group")
```

Like above, we will construct our matrix of bray-curtis dissimilarity, and then conduct our PERMANOVA to compare the three groups.

```
bray_dist<-distance(data, method = "bray")
adonis<-adonis2(bray_dist ~ sample_data(data)$group, permutations = 100)
```

Now, unlike when we calculated alpha diversity, we do not see significant differences between the groups when measured by bray-curtis dissimilarity. So, while the taxa are different in richness and evenness, the composition of the samples is comparable.

Normally, we would not need to continue to a post-hoc test. However, for the sake of demonstration, we will do pairwise comparisons between the groups. This can be accomplished with the pairwiseAdonis package, as shown below:

```
pairwise<-pairwise.adonis(bray_dist, sample_data(data)$group)
```

Now, inspect the `pairwise` object. Are there any significant differences? Is this expected?




```{r}
#covariates



##install.packages("rstatix")


#download file from pastebin
download.file("https://pastebin.com/raw/v6z0WMCK",destfile = "covariates.csv")

covariates<-read.csv("covariates.csv", header = TRUE, row.names = 1)

covariates$sex <- as.factor(covariates$sex)

box<-ggplot(covariates, aes(x=sex, y=dysbiosis_score, color=diagnosis)) + geom_boxplot() + facet_grid(diagnosis ~ .)

scatter<-ggplot(covariates, aes(x=BMI, y=dysbiosis_score, color=diagnosis)) + geom_point() + geom_smooth(method = "lm", se = FALSE, fullrange = TRUE)  + facet_grid(sex ~ .)

scatter<-ggplot(covariates, aes(x=BMI, y=dysbiosis_score, color=diagnosis)) + geom_point() + geom_smooth(method = "lm", se = FALSE, fullrange = TRUE)  + facet_grid(sex ~ high_dysbiosis_score)

#covariates<-within(covariates, nonhuman_reads<-(reads_filtered / reads_raw))
#compare score vs nonhuman reads
scatter<-ggplot(covariates, aes(x=nonhuman_reads, y=dysbiosis_score, color=diagnosis)) + geom_point() + geom_smooth(method = "lm", se = FALSE, fullrange = TRUE)  + facet_grid(sex ~ .)



lm<-lm(dysbiosis_score ~ BMI, data = filter(covariates, covariates$diagnosis == "UC"))


covariates %>% group_by(diagnosis) %>% lm(dysbiosis_score ~ BMI, data = .)

box<-ggplot(covariates, aes(x=sex, y=dysbiosis_score, color=diagnosis)) + geom_boxplot() + facet_grid(diagnosis ~ .)



##two-way anova
aov <- aov(dysbiosis_score ~ sex + diagnosis, data = covariates)
summary(aov)


#one-way ancova
ancova <- lm(dysbiosis_score ~ BMI + sex, data = covariates)
Anova(ancova, type="II")


pwc <- covariates %>% 
  emmeans_test(dysbiosis_score ~ sex, covariate = BMI,
    p.adjust.method = "BH"
    )


#two way ancova
ancova <- lm(dysbiosis_score ~ BMI + sex * diagnosis, data = covariates)
Anova(ancova, type="II")

#Analyze the simple main effect of sex at each level of diagnosis
test2<-covariates %>%
  group_by(diagnosis) %>%
  anova_test(dysbiosis_score ~ BMI + sex)


#Compute pairwise comparisons between treatment groups, using multiple test correction
pwc <- covariates %>% 
  group_by(diagnosis) %>%
  emmeans_test(dysbiosis_score ~ sex, covariate = BMI, p.adjust.method = "BH")



#re-import the data for Maaslin2
data<-read.delim("~/CourseData/MIC_data/AMB_data/amb_module4/rf_data.tsv", header = TRUE, sep = "\t", row.names = 1)
#remove the metadata from this file.
data<-data[,-1:-3]

#download file from pastebin
download.file("https://pastebin.com/raw/4xYQQDC3",destfile = "maaslin2_metadata.csv")

input_metadata<-read.csv("maaslin2_metadata.csv", header = TRUE, row.names = 1)

fit_data = Maaslin2(input_data     = data, 
                    input_metadata = input_metadata, 
                    min_prevalence = 0,
                    normalization  = "NONE",
                    output         = "Maaslin2_out", 
                    fixed_effects  = c("diagnosis", "dysbiosis_score"),
                    reference      = c("diagnosis,nonIBD"))
```


```{r}
#import the data for random forest analysis
data<-read.delim("~/CourseData/MIC_data/AMB_data/amb_module4/rf_data.tsv", header = TRUE)

#subset the data to the metadata variable we are interested in
#2 = dysbiosis score
#3 = high_dysbiosis
#4 = diagnosis
data<-data[,c(3,5:ncol(data))]
mx<-data.matrix(data)
df<-as.data.frame(mx)
#change the class of our metadata from character to factor.
df[,1]<-as.factor(df[,1])

#Separate our dataset into 70% training data and 30% validation data.
set.seed(222)
ind <- sample(2, nrow(df), replace = TRUE, prob = c(0.7, 0.3))
train <- df[ind==1,]
test <- df[ind==2,]

#train the random forest classifier
rf <- randomForest(train[,2:ncol(train)], train[,"high_dysbiosis"], ntree = 501, proximity=TRUE, importance = TRUE)

rf


#view predictions for our data by the classifier
p1 <- predict(rf, train)
p2 <- predict(rf, test)

library(caret)
confusionMatrix(p2, test$high_dysbiosis)

#summarize the predictions in a table
table<-table(observed = test$high_dysbiosis, predicted = p2)
table

#view the confusion matrices for the predicions. Uses caret
#what is the model accuracy?
confusionMatrix(p1, train$high_dysbiosis)
#what is the accuracy with the test data?
confusionMatrix(p2, test$high_dysbiosis)


#view which factors are important in our model
View(rf$importance)
varImpPlot(rf, sort = TRUE, n.var = 15)

pd<-partial(rf, pred.var = "Negativicutes")

plotPartial(pd)

#MDSplot(rf, train$high_dysbiosis)




#test model significance
sig<-rf.significance(rf, xdata = train[,2:ncol(train)], ntree = 501, nperm = 11)
sig

#cross-validate the model
cv<-rf.crossValidation(rf, xdata = train[,2:ncol(train)], ntree = 501, n = 11, p=0.1)
cv


#install.packages("rpart.plot")
library(rpart.plot)
tree <- rpart(high_dysbiosis ~., data = data, method = "class")
rpart.plot(tree)


#Build a ROC plot
pred1<-predict(rf, type = "prob")

pred1[,2]
perf<-prediction(pred1[,2], train$high_dysbiosis)
auc = performance(perf, "auc")

pred3 = performance(perf, "tpr","fpr")
plot(pred3,main="ROC Curve for Random Forest",col=2,lwd=2)
```




```{r}
#import the data for random forest 
data <- read.delim("~/CourseData/MIC_data/AMB_data/amb_module4/rf_data.tsv", header=TRUE)

#data$dysbiosis_score<-round(data$dysbiosis_score, digits = 2)

#subset the data to the metadata variable we are interested in
dysbiosis_df<-data$dysbiosis_score
data<-data[,c(5:ncol(data))]
mx<-data.matrix(data)
df<-as.data.frame(mx)
df<-data.frame(dysbiosis_df, mx)
colnames(df)[1]<-"dysbiosis_score"

#change the class of our metadata from character to factor.
#df[,1]<-as.factor(df[,1])

#Separate our dataset into 70% training data and 30% validation data.
set.seed(222)
ind <- sample(2, nrow(df), replace = TRUE, prob = c(0.7, 0.3))
train <- df[ind==1,]
test <- df[ind==2,]

#train the random forest classifier
rf <- randomForest(train[,2:ncol(train)], train$dysbiosis_score, ntree = 501, proximity=TRUE, importance = TRUE)

rf

plot(rf)
which.min(rf$mse)

#view predictions for our data by the classifier
p1 <- predict(rf, train)
p2 <- predict(rf, test)




#view which factors are important in our model
head(importance(rf))

varImpPlot(rf, sort = TRUE, n.var = 15)


#install.packages("pdp")
library(pdp)


pd <- partial(rf, pred.var = c("Alistipes", "Rikenellaceae"))

pdp1 <- plotPartial(pd, pred.var = c("Alistipes"))

rwb <- colorRampPalette(c("red", "white", "blue"))
pdp2 <- plotPartial(pd, contour = TRUE, col.regions = rwb)


library(gridExtra)
grid.arrange(pdp1, pdp2, ncol = 2)




#grid.arrange(pdp1, pdp2)





#test model significance
sig<-rf.significance(rf, xdata = train[,2:ncol(train)], ntree = 501, nperm = 11)
sig

#cross-validate the model
cv<-rf.crossValidation(rf, xdata = train[,2:ncol(train)], ntree = 501, n = 11, p=0.1)
cv

```