#!/bin/bash
# Grid rows 1-2000: complete_data x MAR, runs 1-100, with intervals and the adaptive sample.fraction.
# Resources are a first guess - set walltime/mem from the pilot.
#PBS -l walltime=24:00:00
#PBS -l select=1:ncpus=2:ompthreads=2:mem=8gb
#PBS -J 1-2000%100
#PBS -N cts_miss_1
#PBS -o logs_1/
#PBS -e logs_1/

module purge
module add tools/prod
module add R/4.3.2-gfbf-2023a

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate sim-env

# Navigate to script directory
cd "${PBS_O_WORKDIR}/.."

# Run R script with parameters: array index, workers, grf threads
Rscript cts_miss_analysis.R "${PBS_ARRAY_INDEX}" 2 2
