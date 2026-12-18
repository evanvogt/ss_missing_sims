#!/bin/bash
# Grid rows 21601-26800: complete_data x MNAR and the single-dataset methods, runs 1-100, with intervals.
# Resources from the pilot (tests/pilot_miss.R): 1 cpu, 1 worker, 1 grf thread.
#PBS -l walltime=02:00:00
#PBS -l select=1:ncpus=1:ompthreads=1:mem=3gb
#PBS -J 21601-26800
#PBS -N cts_miss_4
#PBS -o logs_4/
#PBS -e logs_4/

module purge
module add tools/prod
module add R/4.6.1-gfbf-2026.1

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate miss-env

# Navigate to script directory
cd "${PBS_O_WORKDIR}/.."

# Run R script with parameters: array index, workers, grf threads
Rscript cts_miss_analysis.R "${PBS_ARRAY_INDEX}" 1 1
