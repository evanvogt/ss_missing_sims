#!/bin/bash
# Reads and scores one parameter combination at a time. Resources are a first guess.
#PBS -l walltime=48:00:00
#PBS -l select=1:ncpus=1:ompthreads=1:mem=16gb
#PBS -N cts_miss_metrics

module purge
module add tools/prod
module add R/4.6.1-gfbf-2026.1

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate miss-env

# Navigate to script directory
cd "${PBS_O_WORKDIR}/.."

# Run R script
Rscript cts_miss_metrics.R