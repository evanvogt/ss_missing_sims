#!/bin/bash
# Grid rows 30001-34100: complete_data x MNAR and the single-dataset methods, runs 1-100, with intervals.
# Resources are a first guess - set walltime/mem from the pilot.
#PBS -l walltime=04:00:00
#PBS -l select=1:ncpus=2:ompthreads=2:mem=4gb
#PBS -J 30001-34100%100
#PBS -N cts_miss_5
#PBS -o logs_5/
#PBS -e logs_5/

module purge
module add tools/prod
module add R/4.3.2-gfbf-2023a

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate sim-env

# Navigate to script directory
cd "${PBS_O_WORKDIR}/.."

# Run R script with parameters: array index, workers, grf threads
Rscript cts_miss_analysis.R "${PBS_ARRAY_INDEX}" 2 1
