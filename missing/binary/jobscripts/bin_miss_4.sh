#!/bin/bash
# Grid rows 20001-30000: complete_data x MNAR and the single-dataset methods, runs 1-100, with intervals.
# Resources are a first guess - set walltime/mem from the pilot.
#PBS -l walltime=04:00:00
#PBS -l select=1:ncpus=2:ompthreads=2:mem=4gb
#PBS -J 20001-30000%100
#PBS -N bin_miss_4
#PBS -o logs_4/
#PBS -e logs_4/

module purge
module add tools/prod
module add R/4.3.2-gfbf-2023a

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate sim-env

# Navigate to script directory
cd "${PBS_O_WORKDIR}/.."

# Run R script with parameters: array index, workers, grf threads
Rscript bin_miss_analysis.R "${PBS_ARRAY_INDEX}" 2 1
