#!/bin/bash
# Grid rows 34101-38300: multiple_imputation, runs 1-100, with pooled intervals.
# Resources are a first guess - set walltime/mem from the pilot.
#PBS -l walltime=24:00:00
#PBS -l select=1:ncpus=1:ompthreads=1:mem=16gb
#PBS -J 34101-38300%100
#PBS -N bin_miss_6
#PBS -o logs_6/
#PBS -e logs_6/

module purge
module add tools/prod
module add R/4.3.2-gfbf-2023a

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate sim-env

# Navigate to script directory
cd "${PBS_O_WORKDIR}/.."

# Run R script with parameters: array index, workers, grf threads
Rscript bin_miss_analysis.R "${PBS_ARRAY_INDEX}" 1 1
