#!/bin/bash
# Grid rows 174701-184700: multiple_imputation, runs 101-500, point estimates only.
# Resources from the pilot (tests/pilot_miss.R): 1 cpu, 1 worker, 1 grf thread; keep (% x ncpus) over concurrent arrays <= 390.
#PBS -l walltime=02:00:00
#PBS -l select=1:ncpus=1:ompthreads=1:mem=4gb
#PBS -J 174701-184700%390
#PBS -N bin_miss_21
#PBS -o logs_21/
#PBS -e logs_21/

module purge
module add tools/prod
module add R/4.3.2-gfbf-2023a

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate sim-env

# Navigate to script directory
cd "${PBS_O_WORKDIR}/.."

# Run R script with parameters: array index, workers, grf threads
Rscript bin_miss_analysis.R "${PBS_ARRAY_INDEX}" 1 1
