#!/bin/bash
#PBS -l walltime=02:00:00  
#PBS -l select=1:ncpus=1:ompthreads=1:mem=4gb
#PBS -J 1-771%100
#PBS -N bin_miss_rerun
#PBS -o logs_rerun/
#PBS -e logs_rerun/

module purge
module add tools/prod
module add R/4.6.1-gfbf-2026.1

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate miss-env

# failed job ids
cd "${PBS_O_WORKDIR}"
jobid=$(sed -n "${PBS_ARRAY_INDEX}p" failed_ids.txt)

echo "rerunning index: ${jobid}"

# Navigate to script directory
cd "${PBS_O_WORKDIR}/.."

# Run R script with parameters
Rscript bin_miss_analysis.R "$jobid" 1 1
