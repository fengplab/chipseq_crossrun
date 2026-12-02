#!/bin/bash
#SBATCH --job-name=tune_families
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%j.log
# Motif-family tuning after step 02 (see tune/tune_families.sh --help). Submit from the bundle directory on BeeGFS
# with the crossrun conda env active and a logs/ directory present:
#   mkdir -p logs && sbatch tune/tune_families.sbatch /path/to/config.yaml [options of tune_families.sh]
# FIMO runs one sample per CPU (the config's threads: setting; keep it <= --cpus-per-task).
set -euo pipefail
bash tune/tune_families.sh "${1:?config.yaml}" "${@:2}"
