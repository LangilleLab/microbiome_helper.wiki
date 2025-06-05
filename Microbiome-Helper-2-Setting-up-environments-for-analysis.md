Authors: Robyn Wright
Modifications by: NA

> **Note that this is still a work in progress! We don't guarantee that everything will work :)**

## Functional annotation of metagenomic reads with HMMs

Needs to have all programs used [here](https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-2-Functional-annotation-of-metagenomic-reads-with-HMMs).

## Setup of AWS MH2-2025 image

Launched instance from previous CBW-ICG-2024 image.

Update conda:
```
conda update conda
```

Install latest QIIME2:
```
conda env create \
  --name qiime2-amplicon-2025.4 \
  --file https://raw.githubusercontent.com/qiime2/distributions/refs/heads/dev/2025.4/amplicon/released/qiime2-amplicon-ubuntu-latest-conda.yml
```

Got this warning:
```
For Linux 64, Open MPI is built with CUDA awareness but this support is disabled by default.                                                   
To enable it, please set the environment variable OMPI_MCA_opal_cuda_support=true before                                                       
launching your MPI processes. Equivalently, you can set the MCA parameter in the command line:                                                 
mpiexec --mca opal_cuda_support 1 ...                                                                                                          
                                                                                                                                               
In addition, the UCX support is also built but disabled by default.                                                                            
To enable it, first install UCX (conda install -c conda-forge ucx). Then, set the environment                                                  
variables OMPI_MCA_pml="ucx" OMPI_MCA_osc="ucx" before launching your MPI processes.                                                           
Equivalently, you can set the MCA parameters in the command line:                                                                              
mpiexec --mca pml ucx --mca osc ucx ...                                                                                                        
Note that you might also need to set UCX_MEMTYPE_CACHE=n for CUDA awareness via UCX.                                                           
Please consult UCX's documentation for detail.   
```

Update R:
```
sudo apt update
sudo apt install r-base
```

Remove previous QIIME2 and PICRUSt2:
```
conda env remove -n qiime2-amplicon-2024.2-backup
conda env remove -n picrust2
```

Install latest PICRUSt2:
```
mkdir tools
cd tools
wget https://github.com/picrust/picrust2/archive/refs/tags/v2.6.2.tar.gz
tar xvzf  v2.6.2.tar.gz
cd picrust2-2.6.2/

mamba env create -f picrust2-env.yaml
mamba activate picrust2
pip install --editable .
```

