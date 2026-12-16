#!/bin/bash
# Grid rows 184701-191500: multiple_imputation, runs 101-500, point estimates only.
# Resources are a first guess - set walltime/mem from the pilot.
#PBS -l walltime=02:00:00
#PBS -l select=1:ncpus=1:ompthreads=1:mem=4gb
#PBS -J 184701-191500%190
#PBS -N cts_miss_22
#PBS -o logs_22/
#PBS -e logs_22/

module purge
module add tools/prod
module add R/4.3.2-gfbf-2023a

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate sim-env

# Navigate to script directory
cd "${PBS_O_WORKDIR}/.."

# Run R script with parameters: array index, workers, grf threads
Rscript cts_miss_analysis.R "${PBS_ARRAY_INDEX}" 1 1
