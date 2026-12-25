#!/bin/bash
#SBATCH -A naiss2024-22-108
#SBATCH -J cnt_nospikein

## A node in the main partition has 128 cores and 256GB RAM and it's assigned in full.
## There is a wall clock time limitation for the main partition of 24h. For longer jobs,
## Use -p long. Note that we get charged per-core so use full nodes only if you can make
## use of the cores. Otherwise use -p shared and -c / -n parameters.
#SBATCH -t 12:00:00
#SBATCH -p main

## Note that if you do p shared and -n, you also need to book the amount of memory
## otherwise pipeline gets killed because no memory!
##SBATCH -n 64

source /cfs/klemming/projects/snic/snic2020-15-9/elsasserenv.sh

snakefile="${CPROJ_DIR}/custom_workflows/cutntag/Snakefile"

condaenv="cutntag"

conda activate "${condaenv}"

target_genome="mm39"

echo "target_genome=${target_genome}"
snakemake -p -s "${snakefile}" no_spikein --use-conda --rerun-incomplete --config "target=${target_genome}"
