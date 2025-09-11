#!/bin/bash
# Job name:
#SBATCH --job-name=prepData
#
# Project:
#SBATCH --account=p697 --partition=bigmem
#
# Wall clock limit:
#SBATCH --time=40:00:00
#
# Max memory usage:
#SBATCH --mem-per-cpu=20G
#
# Number of cores:
#SBATCH --cpus-per-task=128

## Set up job environment:
module purge   # clear any inherited modules
module load Python/3.9.6-GCCcore-11.2.0
python3 -m venv /ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/setup_py3
source /ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/setup_py3/bin/activate
set -o errexit # exit on errors

## Do some work:
cd /ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/scripts
python -m prepData_MoBa_doQC.py