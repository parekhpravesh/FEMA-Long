#!/bin/bash
# Job name:
#SBATCH --job-name=exp005_runParallel
#
# Project:
#SBATCH --account=p697 --partition=bigmem
#
# Wall clock limit:
#SBATCH --time=40:00:00
#
# Max memory usage:
#SBATCH --mem-per-cpu=5G
#
# Number of cores:
#SBATCH --cpus-per-task=64

## Set up job environment:
module purge   # clear any inherited modules
module load MATLAB/2023a
set -o errexit # exit on errors

## Do some work:
cd /ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/scripts
matlab -nodisplay -nosplash -nodesktop < exp005_timeit_parallel_randCov_FSE.m