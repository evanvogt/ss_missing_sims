#!/bin/bash
# Pilot for the missing-data jobscripts' resource requests. Runs the grid rows in
# pilot_ids_${OUTCOME}.txt and writes one timing CSV per subjob to
# pilot_out/${OUTCOME}/. Submit from tests/ (mkdir -p logs_pilot first), once per
# setting, with K = the number of lines in pilot_ids_<outcome>.txt:
#   qsub -J 1-K -v OUTCOME=binary,WORKERS=1,THREADS=1 -l select=1:ncpus=1:ompthreads=1:mem=8gb pilot_miss.sh
#   qsub -J 1-K -v OUTCOME=binary,WORKERS=2,THREADS=2 -l select=1:ncpus=2:ompthreads=2:mem=8gb pilot_miss.sh
# Then `Rscript tests/pilot_miss.R summary <outcome>` in an RStudio session.
#PBS -l walltime=48:00:00
#PBS -l select=1:ncpus=1:ompthreads=1:mem=8gb
#PBS -N pilot_miss
#PBS -o logs_pilot/
#PBS -e logs_pilot/

: "${OUTCOME:?pass -v OUTCOME=...}" "${WORKERS:?}" "${THREADS:?}"
[ -n "${PBS_ARRAY_INDEX}" ] || { echo "submit with -J 1-K"; exit 1; }

t0=$(date +%s)
module purge
module add tools/prod
module add R/4.6.1-gfbf-2026.1

eval "$(~/miniforge3/bin/conda shell.bash hook)"
conda activate miss-env
setup_s=$(( $(date +%s) - t0 ))

cd "${PBS_O_WORKDIR}"
idx=$(sed -n "${PBS_ARRAY_INDEX}p" "pilot_ids_${OUTCOME}.txt")
prefix=$([ "${OUTCOME}" = binary ] && echo bin_miss || echo cts_miss)
csv="${PBS_O_WORKDIR}/pilot_out/${OUTCOME}/w${WORKERS}t${THREADS}_${idx}.csv"
mkdir -p "$(dirname "$csv")"
# pilot results go here, never into the real results tree (see *_miss_config.R)
export MISS_RES_PATH="$(cd ../.. && pwd)/results/pilot/${OUTCOME}/w${WORKERS}t${THREADS}"

cd "../missing/${OUTCOME}"
echo "pilot: index ${idx}, ncpus ${NCPUS}, workers ${WORKERS}, threads ${THREADS}"

# package-load cost alone: the analysis script's sources, nothing fitted
t0=$(date +%s)
Rscript -e "suppressMessages({library(here); library(dplyr); for (f in c('dgms', 'models', 'config')) source(here('missing', '${OUTCOME}', paste0('${prefix}_', f, '.R'))); source(here('R', 'utils.R'))})"
load_s=$(( $(date +%s) - t0 ))

t0=$(date +%s)
Rscript "${prefix}_analysis.R" "${idx}" "${WORKERS}" "${THREADS}"
status=$?
wall_s=$(( $(date +%s) - t0 ))

# cpu time and memory as PBS last sampled them: close to, not exactly, final.
# mem is kept only when PBS reports it in kb; anything else is written as NA.
ru=$(qstat -f "${PBS_JOBID}")
echo "${ru}" | grep resources_used
cput_s=$(echo "${ru}" | awk -F' = ' '$1 ~ /resources_used\.cput$/ {split($2, a, ":"); print a[1]*3600 + a[2]*60 + a[3]}')
mem_kb=$(echo "${ru}" | awk -F' = ' '$1 ~ /resources_used\.mem$/ && $2 ~ /^[0-9]+kb$/ {sub("kb", "", $2); print $2}')

{
  echo "idx,ncpus,workers,threads,status,setup_s,load_s,wall_s,cput_s,mem_kb"
  echo "${idx},${NCPUS:-NA},${WORKERS},${THREADS},${status},${setup_s},${load_s},${wall_s},${cput_s:-NA},${mem_kb:-NA}"
} > "${csv}"
