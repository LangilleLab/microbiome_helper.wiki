This page will contain a tutorial


[Working on the Command line](#working-on-the-command-line)
* [A Crash Course in GNU Parallel](#a-crash-course-in-gnu-parallel)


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


First, make your desired output directory (if it doesn't already exist). Then, run FastQC as follows:

```
fastqc -t 4 raw_data/*fastq.gz -o fastqc_out
```
Go to `http://##.uhn-hpc.ca/` (substituting ## for your student number) and navigate to your FastQC output directory. Click on the html files to view the results for each sample.


## A Crash Course in GNU Parallel

Sometimes in bioinformatics, the number of tasks you have to complete can get VERY large. Fortunately, there are several tools that can help us with this. One such tool is GNU Parallel. This tool can simplify the way in which we approach large tasks, and as the name suggests, it can iterate though many tasks in _parallel_, i.e. concurrently. We can use a simple command to demonstrate this.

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

And with that, you're ready to use parallel for all of your bioinformatic needs! We will continue to use it throughout this tutorial and show some additional features along the way.





Run Kneaddata.

```
parallel -j 1 --eta --link 'kneaddata -i1 {1} -i2 {2} -o kneaddata_out -db ~/workspace/ben/GRCh38_PhiX --bypass-trim --remove-intermediate-output' ::: raw_data/*R1_subsampled.fastq.gz ::: raw_data/*R2_subsampled.fastq.gz
```

Concatenate the reads into a single file.

```
perl ~/CourseData/MIC_data/AMB_data/scripts/concat_paired_end.pl -p 4 --no_R_match -o cat_reads kneaddata_out/*_paired_contam*.fastq
```

If the above does not work, you may need to install Perl:

```
conda install conda-forge::perl
```

If it still does not work or you already have Perl installed, you may get an error saying you require Parallel::ForkManager. Fix by executing the following inside your conda environment:

```
conda install bioconda::perl-parallel-forkmanager

```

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


