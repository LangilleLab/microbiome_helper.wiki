### HUMAnN2 Commands

Running [HUMAnN2](http://huttenhower.sph.harvard.edu/humann2) is much more straight-forward than HUMAnN1 and the authors have provided a great [standard workflow](https://bitbucket.org/biobakery/humann2/wiki/Home#markdown-header-standard-workflow), which describes usage examples. One appealing aspect of this tool is that you can specify which steps of the workflow should be skipped so you can input data at whatever step you want. Also, it first runs [MetaPhlAn2](https://bitbucket.org/biobakery/metaphlan2) to determine which taxa represent the majority of community variation and you can use this output file rather than running MetaPhlan2 again yourself.

A basic HUMAnN2 command is showing below, but you can see more options by typing ```humann2 -h```.

```
humann2 --threads 1 --input cat_reads/SAMPLE.fastq  --output humann2_out/
```

Typically you will want to run HUMAnN2 on a number of samples, which you can easily do using the ```parallel``` command (see [this tutorial](https://github.com/LangilleLab/microbiome_helper/wiki/Quick-Introduction-to-GNU-Parallel) if you are new to ```parallel```). The below command will run HUMAnN2 on 4 FASTQs at a time in ```cat_reads/```, each command using 1 thread. There will be a subdirectory created for each sample with ```humann2_out/```.

```
parallel -j 4 'humann2 --threads 1 --input {} --output humann2_out/{/.}' ::: cat_reads/*fastq
```

### HUMAnN1 Commands

Run pre-HUMAnN (DIAMOND search).

```
run_pre_humann.pl -p 4 -o pre_humann/ screened_reads/*
```

Run HUMAnN (link files to HUMAnN "input" directory and then run HUMAnN with ```scons``` command). Note that you can run this in parallel with ```-j``` option (e.g. scons -j 4), but I have found this often causes HUMAnN to unexpectedly error.

```
ln -s $PWD/pre_humann/* ~/programs/humann-0.99/input/
cd ~/programs/humann-0.99/
scons
```

Convert HUMAnN output to STAMP format

```
humann_to_stamp.pl 04b-hit-keg-mpm-cop-nul-nve-nve.txt > hummann_modules.spf
humann_to_stamp.pl 04b-hit-keg-mpt-cop-nul-nve-nve.txt > hummann_pathways.spf
humann_to_stamp.pl 01b-hit-keg-cat.txt > hummann_kos.spf
```
