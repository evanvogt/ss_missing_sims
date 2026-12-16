#!/bin/bash
# Grid rows 10001-20000: complete_data x MNAR and the single-dataset methods, runs 1-100, with intervals.
# Resources are a first guess - set walltime/mem from the pilot.
#PBS -l walltime=04:00:00
#PBS -l select=1:ncpus=2:ompthreads=2:mem=4gb
#PBS -J 10001-20000%100
#PBS -N cts_miss_3
#PBS -o logs_3/
#PBS -e logs_3/

module purge
module add tools/prod
module add R/4.3.2-gfbf-2023a

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate sim-env

# Navigate to script directory
cd "${PBS_O_WORKDIR}/.."

# Run R script with parameters: array index, workers, grf threads
Rscript cts_miss_analysis.R "${PBS_ARRAY_INDEX}" 2 1
