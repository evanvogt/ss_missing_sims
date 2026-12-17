#!/bin/bash
# Grid rows 168301-174700: complete_data and the single-dataset methods, runs 101-500, point estimates only.
# Resources from the pilot (tests/pilot_miss.R): 1 cpu, 1 worker, 1 grf thread; keep (% x ncpus) over concurrent arrays <= 390.
#PBS -l walltime=01:00:00
#PBS -l select=1:ncpus=1:ompthreads=1:mem=3gb
#PBS -J 168301-174700%390
#PBS -N cts_miss_20
#PBS -o logs_20/
#PBS -e logs_20/

module purge
module add tools/prod
module add R/4.3.2-gfbf-2023a

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate sim-env

# Navigate to script directory
cd "${PBS_O_WORKDIR}/.."

# Run R script with parameters: array index, workers, grf threads
Rscript cts_miss_analysis.R "${PBS_ARRAY_INDEX}" 1 1
