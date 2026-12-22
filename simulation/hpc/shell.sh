#!/bin/bash
#
#SBATCH --job-name=sim_study
#SBATCH --output=/dev/null
#
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --chdir="./"
#
# --array and --time are given to sbatch; CONFIG, OFFSET, ITERS and N are
# passed with --export (see README). Each array task runs ITERS consecutive
# simulation IDs, starting at OFFSET + (task - 1) * ITERS + 1.

: "${CONFIG:?CONFIG not set - pass it with sbatch --export}"
: "${ITERS:?ITERS not set - pass it with sbatch --export}"
: "${N:?N not set - pass it with sbatch --export}"

FIRST=$(( ${OFFSET:-0} + (SLURM_ARRAY_TASK_ID - 1) * ITERS + 1 ))
LAST=$(( FIRST + ITERS - 1 ))
if (( LAST > N )); then LAST=$N; fi

FAILED=0
for (( REAL_ID=FIRST; REAL_ID<=LAST; REAL_ID++ )); do
  # one failed iteration does not stop the others in this task
  Rscript "simulation/hpc/run_simulation_hpc.R" "$CONFIG" "$REAL_ID" || FAILED=$(( FAILED + 1 ))
done

# non-zero exit if anything failed, so sacct shows the task as FAILED
if (( FAILED > 0 )); then exit 1; fi
