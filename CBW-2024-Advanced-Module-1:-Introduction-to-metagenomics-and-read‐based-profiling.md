

[Working on the Command line](#working-on-the-command-line)
* [A Crash Course in GNU Parallel](#a-crash-course-in-gnu-parallel)
* [Quality Control](#quality-control)
  * [Visualization with FastQC](#visualization-with-fastqc)
  * [Filtering with Kneaddata](#filtering-with-kneaddata)
* [Generating Taxonomic Profiles](#generating-taxonomic-profiles)


[Working in R Studio](#working-in-r-studio)




Bioinformatic Tool Citations
* [Parallel](https://www.gnu.org/software/parallel/parallel_tutorial.html)
* FastQC
* Kneaddata
* Bowtie2
* Kraken2
* Bracken
* Kraken-biom
* MetaPhlAn 3.1





# Working on the Command Line

Copy the files to your working directory.

```
cp -r ~/CourseData/MIC_data/AMB_data/raw_data/ .
```



## A Crash Course in GNU Parallel

Sometimes in bioinformatics, the number of tasks you have to complete can get VERY large. Fortunately, there are several tools that can help us with this. One such tool is [GNU Parallel](https://www.gnu.org/software/parallel/parallel_tutorial.html). This tool can simplify the way in which we approach large tasks, and as the name suggests, it can iterate though many tasks in _parallel_, i.e. concurrently. We can use a simple command to demonstrate this.

```
parallel 'echo {}' ::: a b c
```

With the command above, the program contained within the quotation marks `' '` is `echo`. This program is run 3 times, as there are 3 inputs listed after the `:::` characters. What happens if there are multiple lists of inputs? Try the following:

```
parallel 'echo {}' ::: a b c ::: 1 2 3
```

Here, we have demonstrated how `parallel` treats multiple inputs. It uses all combinations of one of each from `a b c` and `1 2 3`. But, what if we wanted to use 2 inputs that were sorted in a specific order? This is where the `--link` flag becomes particularly useful. Try the following:

```
parallel --link 'echo {}' ::: a b c ::: 1 2 3
```

In this case, the inputs are "linked", such that only one of each is used. If the lists are different lengths, `parallel` will go back to the beginning of the shortest list and continue to use it until the longest list is completed. You do not have to run the following command, as the output is provided to demonstrate this.

```
$ parallel --link 'echo {}' ::: light dark ::: red blue green
> light red
> dark blue
> light green
```
Notice how `light` appears a second time (on the third line of the output) to satisfy the length of the second list.

Another useful feature is specifying _which_ inputs we give parallel are to go _where_. This can be done intuitively by using multiple brackets `{ }` containing numbers corresponding to the list we are interested in. Again, you do not have to run the following command, as the output is provided to demonstrate this.

```
$ parallel --link 'echo {1} {3}; echo {2} {3}' ::: one red ::: two blue ::: fish
> one fish
> two fish
> red fish
> blue fish
```

Finally, a handy feature is that `parallel` accepts files as inputs. This is done slightly differently than before, as we need to use four colon characters `::::` instead of three. Parallel will then read each line of the file and treat its contents as a list. You can also mix this with the three-colon character lists `:::` you are already familiar with. Using the following code, create a test file and use `parallel` to run the `echo` program:

```
echo -e "A\nB\nC" > test.txt
parallel --link 'echo {2} {1}' :::: test.txt ::: 1 2 3
```

And with that, you're ready to use parallel for all of your bioinformatic needs! We will continue to use it throughout this tutorial and show some additional features along the way. There is also a cheat-sheet [here](https://www.gnu.org/software/parallel/parallel_cheat.pdf) for quick reference.

## Quality Control

### Visualization with FastQC

First, make your desired output directory (if it doesn't already exist). Then, run FastQC as follows:

```
fastqc -t 4 raw_data/*fastq.gz -o fastqc_out
```
Go to `http://##.uhn-hpc.ca/` (substituting ## for your student number) and navigate to your FastQC output directory. Click on the **.html** files to view the results for each sample. Let's look at the Per base sequence quality tab. This shows a boxplot representing the quality of the base call for each position of the read. In general, due to the inherent degradation of quality with increased sequence length, the quality scores will trend downward as the read gets longer. However, you may notice that for our samples this is not the case! This is because for the purpose of this tutorial, your raw data has already been trimmed.

More often, per base sequence quality will look like the following. The FastQC documentation provides examples of "[good](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/good_sequence_short_fastqc.html#M1)" and "[bad](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/bad_sequence_fastqc.html)" data. These examples are also shown below:

![image](https://github.com/LangilleLab/microbiome_helper/assets/106988687/1ceec41e-f7ae-4763-889d-a24e95384d57)

Which of the graphs does your data resemble more closely?
What can we do if data fails the Per Base Sequence Quality module?

Now, you may have also noticed that most of the samples fail the "Per Base Sequence Content" module of FastQC. Let's look at our visualization:

![image](https://github.com/LangilleLab/microbiome_helper/assets/106988687/10887a71-fe6d-495a-9313-f4e11101d6ce)

This specific module plots out the proportion of each base position in a file, and raises a warning/error if there are large discrepancies in base proportions. In a given sequence, the lines for each base should run in parallel, indicating that the base calling represents proper nucleotide pairing. Additionally, the A and T lines may appear separate from the G and C lines, which is a consequence of the GC content of the sample. The relative amount of each base reflects the overall amount of the bases in the genome, and should not be imbalanced. When this is not the case, the sequence composition is **biased**. A common cause of this is the use of primers, which throws off our sequence content at the beginning of the read. Fortunately, although the module error stems from this bias, according to the [FastQC documentation for this module](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/3%20Analysis%20Modules/4%20Per%20Base%20Sequence%20Content.html#:~:text=Whilst%20this%20is%20a%20true%20technical%20bias%2C%20it%20isn%27t%20something%20which%20can%20be%20corrected%20by%20trimming%20and%20in%20most%20cases%20doesn%27t%20seem%20to%20adversely%20affect%20the%20downstream%20analysis.) it will not largely impact our downstream analysis.

The other modules are explained in depth in the [FastQC Module Help Documentation](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/3%20Analysis%20Modules/)


### Filtering with KneadData

KneadData is a tool which "wraps" several programs to create a pipeline that can be executed with one command. Remember that these reads have already been trimmed for you - this is in fact one of KneadData's functionalities. For this tutorial though, we will use KneadData to filter our reads for contaminant sequences against a human database.

Kneaddata outputs many files for each sample we provide it. These include:
* paired sequences which match our database;
* singletons which match our database;
* paired sequences that **do not** match our database;
* singletons that **do not** match our database;
* and some others.

First, we want to activate our `conda` environment where KneadData and our other tools for this tutorial are installed:

```
conda activate taxonomic
```

Then, run KneadData, using parallel, with the following command:

```
parallel -j 1 --eta --link 'kneaddata -i1 {1} -i2 {2} -o kneaddata_out -db ~/CourseData/MIC_data/tools/GRCh38_PhiX --bypass-trim --remove-intermediate-output' ::: raw_data/*R1_subsampled.fastq.gz ::: raw_data/*R2_subsampled.fastq.gz
```

While `kneaddata` is running, consider the following:
The GRCh38_PhiX database is made up of the human genome. Of the four output files specified above, which should we choose for analyzing the microbiome?

You can check out all of the files that `kneaddata` has produced by listing the contents of the output directory (there is a lot!). Take note of how the files are differentiated from one another, and try to identify some of the files we are interested in. Once `kneaddata` is complete, we want to stitch our reads together into a single file. This is accomplished with a Perl script from our very own [Microbiome Helper](https://github.com/LangilleLab/microbiome_helper/blob/master/concat_paired_end.pl). For your convenience, it is already on your student instance.

with the Perl script, concatenate the reads into a single file:

```
perl ~/CourseData/MIC_data/AMB_data/scripts/concat_paired_end.pl -p 4 --no_R_match -o cat_reads kneaddata_out/*_paired_contam*.fastq
```
The script finds paired reads that match a given _regex_ and outputs the combined files.
* We first specify that our program is to be run with Perl, and then provide the path to the program.
* The `-p` flag specifies how many processes to run in parallel. The default is to do one process at a time, so using `-p 4` speeds things up.
* The `--no_R_match` option tells the script that our read pairs are differentiated by `*_1.fastq` instead of `*_R1.fastq`.
* The `-o` flag specifies the directory where we want the concatenated files to go.
* Our regex matches the paired reads that do not align to the human database from the KneadData output. This is because the reads that aren't "contaminants" actually align to the human genome, so what we are left with could contain microbial reads.
  * Consider that our files of interest are named something like `MSMB4LXW_R1_subsampled_kneaddata_GRCh38_PhiX_bowtie2_paired_contam_1.fastq`. If we want to match all of our paired contaminant files with a regex, we can specify the string unique to those filenames `_paired_contam`, and use wildcards `*` to fill the parts of the filename that will change between samples.

If the above does not work, you may need to install Perl:

```
conda install conda-forge::perl
```

If it still does not work or you already have Perl installed, you may get an error saying you require Parallel::ForkManager. Fix by executing the following inside your conda environment:

```
conda install bioconda::perl-parallel-forkmanager

```

## Generating Taxonomic Profiles

Check number of reads in output:
```
wc -l cat_reads/*
```

concatenate the raw data, then unzip it (the ";" lets you enter multiple command lines that will execute in series).
```
perl ~/CourseData/MIC_data/AMB_data/scripts/concat_paired_end.pl -p 4 -o cat_reads_full raw_data/*.fastq.gz
gunzip cat_reads_full/*.gz
```

Run Kraken.

```
parallel -j 2 --eta 'kraken2 --db ~/CourseData/MIC_data/tools/k2_standard_08gb --output kraken2_outraw/{/.}.kraken --report kraken2_kreport/{/.}.kreport' {} ::: cat_reads/*.fastq.gz
```

Run Bracken.

```
parallel -j 2 --eta 'bracken -d ~/CourseData/MIC_data/tools/kraken2_standard_08gb -i {} -o bracken_out{/.}.species.bracken -r 100 -l S -t 1' ::: kraken2_kreport/*.kreport
```


run kraken-biom:


```
kraken-biom.py kraken2_kreport/*bracken_species.kreport -m mgs_metadata.tsv -o mgs.biom --fmt json
```

# Working in R


