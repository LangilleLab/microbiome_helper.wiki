### Filtering out Contaminants and Low-Quality Sequences with [Kneaddata](https://bitbucket.org/biobakery/kneaddata/wiki/Home)

```kneaddata``` is a helpful wrapper script for a number of pre-processing tools, including [Bowtie2](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml) to screen out contaminant sequences and [Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic) to exclude low-quality sequences. We also have written wrapper scripts to run these tools (see below), but using ```kneaddata``` allows for more flexibility in options.

A basic kneaddata command can be run like this (for paired-end data):
```
kneaddata -i sample_R1.fastq -i sample_R2.fastq -o kneaddata_out -db /path/to/bowtie2/db --trimmomatic /path/to/trimmomatic 
```

To run an example on all FASTQs on the Virtual Box you can use a command like this (it's a good idea to use the ```--dry-run``` option with ```parallel``` to double-check the correct forward and reverse FASTQs are being run together):

```
parallel -j 1 --eta --noswap 'kneaddata -i {1} -i {2} -o kneaddata_out/ -db /home/shared/bowtiedb/GRCh38_PhiX  --trimmomatic /usr/local/prg/Trimmomatic-0.36/ -t 4 --trimmomatic-options "SLIDINGWINDOW:4:20 MINLEN:50" --bowtie2-options "--very-sensitive --mm --dovetail" --remove-intermediate-output' ::: subsampled_fastqs/*_R1.fastq ::: subsampled_fastqs/*_R2.fastq
```

### Wrapper script for Bowtie2

Our ```run_contaminant_filter.pl``` script wraps [Bowtie2](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml) to screen out human sequences. You can use the script like so:

```    
run_contaminant_filter.pl -p 4 -o screened_reads/ stitched_reads/*.assembled*
```

Note that the hg19 FASTA (or whatever reference you're using) and Bowtie2 index files need to be in ```/home/shared/bowtiedb/hg19``` and bowtie2 needs to be in your PATH if you want to filter out human reads.

Alternatively you could use ```run_deconseq.pl``` instead, but it is much slower.

### Wrapper script for Trimmomatic