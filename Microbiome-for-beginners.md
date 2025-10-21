# Microbiome for beginners

This section is currently under construction, and we hope to collect resources (recommended reading, helpful tutorials, etc.) that are useful to those just starting out in microbiome research. This is aimed at new members of the lab group, but we think it may be useful for others, too. If there are resources that you have found helpful and we haven't included here, we'd love to hear about them. It won't be necessary to work through everything that's here in order for you to be able to process your own data, but different parts of it will probably be useful at different stages. 

If you are at Dalhousie, we would encourage you to join our [Dalhousie Microbiome User Group](http://dalmug.org/) (DalMUG) -  we hold a journal club every two weeks where we discuss a new microbiome paper. You can find summaries of previous papers on the site, and also join the Google group where we send out details of the next meetings and sometimes other useful things like upcoming conferences. These are informal meetings where one person will usually lead the discussion on a paper, but anyone should feel welcome to jump in with questions or comments. 

## Descriptions of work flows

These are all YouTube videos giving an overview of some aspect of microbiome sequencing or data analysis.

- Amplicon sequencing - [16S rRNA gene sequencing](https://www.youtube.com/watch?v=cRLlrzh7lRI), [Illumina YouTube webinar](https://www.youtube.com/watch?v=Gj1fGbVGPn0), [What is 16S sequencing?](https://www.youtube.com/watch?v=U75SSJRzu3g)
- Amplicon sequencing taxonomic analysis - [Bioinformatic analysis of 16S rRNA sequencing data](https://www.youtube.com/watch?v=bdyfS4HMWQc)
- Amplicon sequencing functional prediction
- Shotgun metagenomic sequencing - [Introduction to metagenomics](https://www.youtube.com/watch?v=TnWeVUx5ERU)
- Taxonomic analysis of shotgun metagenomic sequencing - [IMPACTT 2022](https://www.youtube.com/watch?v=TGtChWlN1vw)
- Functional analysis of shotgun metagenomic sequencing - [IMPACTT 2022](https://www.youtube.com/watch?v=RDAgdHTRB-I)
- Construction of Metagenome Assembled Genomes (MAGs) from shotgun metagenomic sequencing data - [Metagenome Analysis, Binning and Extracting Genomes](https://www.youtube.com/watch?v=BC9sxqAEs2s)
- Other - [16S sequencing vs shotgun metagenomics](https://www.youtube.com/watch?v=kXYJ_Dc9qcc), [Canadian Bioinformatics Workshops](https://www.youtube.com/channel/UCKbkfKk65PZyRCzUwXOJung) (series of tutorials from different years that the workshops were run)
- Introduction to Microbial 'Omics on the [Meren Lab website](https://merenlab.org/momics/) (not a Youtube video)

## Recommended tutorials to work through

- [Patrick Schloss](http://www.schlosslab.org/) posts a weekly code club YouTube tutorial. These are aimed at some general topics in using R for data analysis, but are taught by a microbiome researcher and we think many are very useful. There are quite a lot available so we think it would be worth you working through at least some of them that seem like they would be of interest to you. Find a full list of them [here](https://riffomonas.org/code_club/)
- [Microbiome Helper Amplicon sequencing](https://github.com/LangilleLab/microbiome_helper/wiki/Amplicon-SOP-v2-(qiime2-2020.8)) - this is the standard amplicon sequencing workflow that we use in the lab.
- [QIIME2 tutorials](https://docs.qiime2.org/2022.2/tutorials/) - there are several different tutorials that you can work through on the QIIME2 website, with some toy data to use. 
- [Metagenome analysis tutorials/workshops](https://github.com/LangilleLab/microbiome_helper/wiki/Metagenomics-(taxonomic-annotation;-IMPACTT-2022))
- Note that there are some further tutorials in the random section at the bottom of this page.

## Recommended reading

Here we have some papers that we think give a great overview of microbiome research and what a typical analysis workflow might look like as well as some papers that give a deeper dive on a particular topic. It is worth noting that as microbiome research is still a relatively new field (as we know it now, at least - leaning heavily on nucleic acid sequencing and bioinformatics for analysis). There are therefore several topics that are a bit contentious and many researchers disagree on the correct, or best, way to deal with them. In several cases, there are multiple methods/tools that are all designed for the same task. Researchers will also often have particular tools that they like using and may feel strongly about the use of different tools - or there may be tools that are possibly able to perform "better" than those, but if development isn't continued then these can often become very difficult to actually use (particularly for someone for which bioinformatics is only a small part of the methods that they use). My personal take on this is that the most important thing is that you should understand the methods you use, know why you are using those methods and also be aware of what the limitations of those methods are. 

### General overview

- Gavin M. Douglas & Morgan G.I. Langille (2021) [A primer and discussion on DNA-based microbiome data and related bioinformatics analyses](https://peercommunityjournal.org/item/10.24072/pcjournal.2.pdf)
- Rob Knight, Alison Vrbanac, Bryn C. Taylor, et al. (2018) [Best practices for analysing microbiomes](https://doi.org/10.1038/s41579-018-0029-9)
- André M. Comeau, Gavin M. Douglas & Morgan G. I. Langille (2017) [Microbiome Helper: a Custom and Streamlined Workflow for Microbiome Research](https://doi.org/10.1128/mSystems.00127-16)
- Gareth Trubl & Alexander J. Probst (2025) [Clarifying Terminology in Microbial Ecology: A Call for Precision in Scientific Communication](https://enviromicro-journals.onlinelibrary.wiley.com/doi/abs/10.1111/1462-2920.70177)

### Amplicon sequencing methods

- [QIIME2](https://qiime2.org/): Evan Bolyen, Jai R. Rideout, Matthew R. Dillon, et al. (2019) [Reproducible, interactive, scalable and extensible microbiome data science using QIIME 2](https://doi.org/10.1038/s41587-019-0209-9)
- [mothur](https://mothur.org/): Patrick D. Schloss, Sarah L. Westcott, Thomas Ryabin, et al. (2009) [Introducing mothur: Open-Source, Platform-Independent, Community-Supported Software for Describing and Comparing Microbial Communities](https://doi.org/10.1128/AEM.01541-09)
- Patrick D. Schloss (2020) [Reintroducing mothur: 10 Years Later](https://doi.org/10.1128/AEM.02343-19)
- Benjamin J. Callahan, Paul J. McMurdie, Michael J. Rosen, et al. (2016) [DADA2: High-resolution sample inference from Illumina amplicon data](https://doi.org/10.1038/nmeth.3869)
- Amnon Amir, Daniel McDonald, Jose A. Navas-Molina, et al. (2017) [Deblur Rapidly Resolves Single-Nucleotide Community Sequence Patterns](https://doi.org/10.1128/mSystems.00191-16)
- Jacob T. Nearing, Gavin M. Douglas, André M. Comeau & Morgan G.I. Langille (2018) [Denoising the Denoisers: an independent evaluation of microbiome sequence error-correction approaches](https://peerj.com/articles/5364/)
- [PICRUSt2-SC](https://github.com/picrust/picrust2): Robyn J. Wright & Morgan G.I. Langille (2025) [PICRUSt2-SC: an update to the reference database used for functional prediction within PICRUSt2](https://doi.org/10.1093/bioinformatics/btaf269)
- [PICRUSt2](https://github.com/picrust/picrust2): Gavin M. Douglas, Vincent J. Maffei, Jesse R. Zaneveld, et al. (2020) [PICRUSt2 for prediction of metagenome functions](https://doi.org/10.1038/s41587-020-0548-6)
- Morgan G.I. Langille, Jesse Zaneveld, J. Gregory Caporaso, et al. (2013) [Predictive functional profiling of microbial communities using 16S rRNA marker gene sequences](https://doi.org/10.1038/nbt.2676)

### Metagenomic methods

- [Kraken](https://ccb.jhu.edu/software/kraken/): Derrick E. Wood & Steven L. Salzberg (2014) [Kraken: ultrafast metagenomic sequence classification using exact alignments](https://doi.org/10.1186/gb-2014-15-3-r46)
- [Kraken2](https://ccb.jhu.edu/software/kraken2/): Derrick E. Wood, Jennifer Lu & Ben Langmead (2019) [Improved metagenomic analysis with Kraken 2](https://doi.org/10.1186/s13059-019-1891-0)
- [MetaPhlAn](http://huttenhower.sph.harvard.edu/metaphlan/): Nicola Segata, Levi Waldron, Annalisa Ballarini, et al. (2012) [Metagenomic microbial community profiling using unique clade-specific marker genes](https://doi.org/10.1038/nmeth.2066)
- [BioBakery 3](): Francesco Beghini, Lauren J. McIver, Aitor Blanco-Míguez, et al. (2021) [Integrating taxonomic, functional, and strain-level profiling of diverse microbial communities with bioBakery 3](https://elifesciences.org/articles/65088)
- [Anvi'o](https://anvio.org/): A. Murat Eren, Evan Kiefl, Alon Shaiber, et al. (2020) [Community-led, integrated, reproducible multi-omics with anvi’o](https://doi.org/10.1038/s41564-020-00834-3)
- [POMs](https://github.com/gavinmdouglas/POMS): Gavin M. Douglas, Molly G. Hayes, Morgan G.I. Langille, et al. (preprint) [Integrating phylogenetic and functional data in microbiome studies](https://doi.org/10.1101/2022.02.21.480893)

### Biases

- Jacob T. Nearing, André M. Comeau & Morgan G.I. Langille (2021) [Identifying biases and their potential solutions in human microbiome studies](https://microbiomejournal.biomedcentral.com/articles/10.1186/s40168-021-01059-0)

### Compositional data analysis

- Gregory B. Gloor, Jean M. Macklaim, Vera Pawlowsky-Glahn & Juan J. Egozcue (2017) [Microbiome Datasets Are Compositional: And This Is Not Optional](https://doi.org/10.3389/fmicb.2017.02224)

### Rarefying

- Paul J. McMurdie & Susan P. Holmes (2014) [Waste Not, Want Not: Why Rarefying Microbiome Data Is Inadmissible](https://doi.org/10.1371/journal.pcbi.1003531)

### Differential abundance analysis

- Jacob T. Nearing, Gavin M. Douglas, Molly G. Hayes, et al. (2022) [Microbiome differential abundance methods produce different results across 38 datasets](https://doi.org/10.1038/s41467-022-28034-z)
- Sophie Weiss, Zhenjiang Zech Xu, Shyamal Peddada, et al. (2017) [Normalization and microbial differential abundance strategies depend upon data characteristics](https://doi.org/10.1186/s40168-017-0237-y)

### Additional considerations for metagenomic analyses

- Robyn J. Wright, André M. Comeau & Morgan G.I. Langille (preprint) [From defaults to databases: parameter and database choice dramatically impact the performance of metagenomic taxonomic classification tools](https://doi.org/10.1101/2022.04.27.489753)
- Alexander Sczyrba, Peter Hofmann, Peter Belmann et al. (2017) [Critical Assessment of Metagenome Interpretation—a benchmark of metagenomics software](https://doi.org/10.1038/nmeth.4458)
- Fernando Meyer, Adrian Fritz, Zhi-Luo Deng, et al. (2022) [Critical Assessment of Metagenome Interpretation: the second round of challenges](https://doi.org/10.1038/s41592-022-01431-4) - you can read a summary of the discussion our DalMUG journal club had about the preprint of this paper [here](http://dalmug.org/CAMI2_preprint/).

# Slightly random resources, mainly taken from Twitter

- [Writing a scientific article for beginners](https://www.sciencedirect.com/science/article/abs/pii/S1878764915001606)
- [Resources for grad students (Twitter thread)](https://twitter.com/kaitlin_fogg/status/1192917053209899008)
- [Coding Club data science for ecologists](https://ourcodingclub.github.io/tutorials.html) and [also here](https://ourcodingclub.github.io/course.html)
- [Impressive plots made with ggplot (Twitter thread)](https://twitter.com/TrevorABranch/status/1223320448361828352?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [Writing a good introduction](https://www.annaclemens.com/blog/introduction-section-scientific-paper-article)
- [Examples of academic/personal websites (Twitter thread)](https://twitter.com/ameliakwinter/status/1249535083309981697?s=20&t=GMHEHr5FImGLwBCd5raXSA) and [more examples of academic/personal websites (another Twitter thread)](https://twitter.com/Brooke_Criswell/status/1278382925638258690?s=20&t=GMHEHr5FImGLwBCd5raXSA) and [more examples of academic/personal websites (Twitter thread again)](https://twitter.com/MrAkashTrivedi/status/1387074058596978695?s=20&t=GMHEHr5FImGLwBCd5raXSA) and [examples of grad students websites (Twitter thread)](https://twitter.com/JustineASmith/status/1488975862779105282?s=20&t=GMHEHr5FImGLwBCd5raXSA) and [examples of student and postdoc websites (Twitter thread)](https://twitter.com/neubadah/status/1558501175707795456?s=20&t=GMHEHr5FImGLwBCd5raXSA) and [websites or apps for creating them (Twitter thread)](https://twitter.com/ignaciojduran/status/1359464515407122441?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [Writing the discussion (Twitter thread)](https://twitter.com/Sara_elss/status/1251822072029945858)
- [Free to read (I think?) Springer textbooks](https://link.springer.com/search?facet-content-type=%22Book%22&package=mat-covid19_textbooks&%23038;facet-language=%22En%22&%23038;sortOrder=newestFirst&%23038;showAll=true)
- [Matplotlib cheat sheet](https://twitter.com/dr_shlee/status/1282772480046891010?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [Practical Python programming course](https://dabeaz-course.github.io/practical-python/)
- [Writing a response to reviewers](https://telliamedrevisited.wordpress.com/2020/07/15/how-to-write-a-response-to-reviewers-in-ten-easy-steps/)
- [GIVE: A Framework of Assumptions for Constructive Review Feedback](https://pubs.acs.org/doi/10.1021/acs.est.0c04119)
- [Basics of R for ecologists (YouTube)](https://www.youtube.com/watch?v=YKvkXKeGoa8)
- [R cheat sheets](https://twitter.com/OpenAcademics/status/1314614244843819010?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [Classes on data visualisation in R](https://wilkelab.org/SDS375/syllabus.html) and [more classes on data visualisation in R](https://datavizs21.classes.andrewheiss.com/)
- [Academic language (Twitter thread)](https://twitter.com/bjenquist/status/1378088955036364802?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [R Studio keyboard shortcuts (Twitter thread)](https://twitter.com/kc_analytics/status/1378770803454529538?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [How to write a cover letter for manuscript submission (Twitter thread)](https://twitter.com/DrBreaky/status/1385863882816647169?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [Choosing a colour palette (Twitter thread)](https://twitter.com/moriah_taylor58/status/1395431000977649665?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [Introduction to scripting](https://astrobiomike.github.io/unix/scripting)
- [Resources for learning bioinformatics (Twitter thread)](https://twitter.com/michaelhoffman/status/1407143481479503873?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [Using ggtree workshop](https://github.com/agmcfarland/r_phylogenetics_worshop)
- [Useful one-liners for bioinformatics](https://github.com/stephenturner/oneliners)
- [Another R for ecologists course](https://www.rforecology.com/)
- [Bioinformatics data skills textbook](https://www.amazon.com/Bioinformatics-Data-Skills-Reproducible-Research/dp/1449367372) (not free and I have not personally read it, just seen it recommended)
- [How to tell a compelling story in scientific presentations](https://www.nature.com/articles/d41586-021-03603-2) and [best practices for giving scientific presentations (Twitter thread)](https://twitter.com/tjsharpton/status/1497331374134480898?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [Designing posters (Twitter thread)](https://twitter.com/iamscicomm/status/1532895329045168133?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [Tips on making discussions better (Twitter thread)](https://twitter.com/vineet_chopra/status/1537843032287870977?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [Website for deciding on the best visualisation for your data](https://www.data-to-viz.com/)
- [Introduction to bioinformatics and computational biology course](https://liulab-dfci.github.io/bioinfo-combio/)
- [R tidyverse bootcamp](https://r-bootcamp.netlify.app/)
- [Intro to programming in Python lecture notes](https://github.com/benedictpaten/intro_python)
- [Preparing to give a talk (Twitter thread)](https://twitter.com/ItaiYanai/status/1597793126454001664?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [ggplot advent CalendaR](https://github.com/kiirsti/ggplot_adventcalendaR)
- [Common writing mistakes (Twitter thread)](https://twitter.com/scientistswrite/status/1604869669080408064?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [ChatGPT for those who write code (Twitter thread)](https://twitter.com/svpino/status/1611357154514186241?s=20&t=GMHEHr5FImGLwBCd5raXSA)
- [R packages for data visualisation](https://medium.com/@jchen001/20-r-packages-for-data-visualization-that-you-may-not-know-of-3276b468101f)
- [Data Viz inspiration](https://www.dataviz-inspiration.com/)