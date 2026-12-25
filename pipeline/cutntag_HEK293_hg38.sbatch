#!/bin/bash -l

#SBATCH -A naiss2024-22-108
#SBATCH -p core
#SBATCH -n 2
#SBATCH -t 40:00:00
#SBATCH -M rackham
#SBATCH -J cnt_nospikein

module load bioinfo-tools

uppmax_profile="/proj/snic2020-15-9/minute-uppmax-conf/minute_rackham"
snakefile="/proj/snic2020-15-9/custom_workflows/cutntag/Snakefile"
condaenv="/proj/snic2020-15-9/condaenv/cutntag"

conda activate "${condaenv}"

target_genome="hg38"

snakemake -p -s "${snakefile}" no_spikein --profile "${uppmax_profile}" --use-conda --rerun-incomplete --config "target=${target_genome}"
