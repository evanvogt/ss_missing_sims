#!/bin/bash
# Grid rows 26801-30100: multiple_imputation, runs 1-100, with pooled intervals.
# Resources from the pilot (tests/pilot_miss.R): 1 cpu, 1 worker, 1 grf thread.
#PBS -l walltime=24:00:00
#PBS -l select=1:ncpus=1:ompthreads=1:mem=4gb
#PBS -J 26801-30100
#PBS -N bin_miss_5
#PBS -o logs_5/
#PBS -e logs_5/

module purge
module add tools/prod
module add R/4.6.1-gfbf-2026.1

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate miss-env

# Navigate to script directory
cd "${PBS_O_WORKDIR}/.."

# Run R script with parameters: array index, workers, grf threads
Rscript bin_miss_analysis.R "${PBS_ARRAY_INDEX}" 1 1
