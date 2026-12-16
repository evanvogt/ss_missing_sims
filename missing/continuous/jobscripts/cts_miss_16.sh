#!/bin/bash
# Grid rows 128301-138300: complete_data and the single-dataset methods, runs 101-500, point estimates only.
# Resources are a first guess - set walltime/mem from the pilot.
#PBS -l walltime=01:00:00
#PBS -l select=1:ncpus=1:ompthreads=1:mem=3gb
#PBS -J 128301-138300%190
#PBS -N cts_miss_16
#PBS -o logs_16/
#PBS -e logs_16/

module purge
module add tools/prod
module add R/4.3.2-gfbf-2023a

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate sim-env

# Navigate to script directory
cd "${PBS_O_WORKDIR}/.."

# Run R script with parameters: array index, workers, grf threads
Rscript cts_miss_analysis.R "${PBS_ARRAY_INDEX}" 1 1
