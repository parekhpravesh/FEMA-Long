#!/bin/bash
# Job name:
#SBATCH --job-name=exp001_run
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
module load R/4.2.1-foss-2022a
module load MATLAB/2023a
set -o errexit # exit on errors

## Do some work:
cd /ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/scripts
matlab -nodisplay -nosplash -nodesktop < exp001_wrapper_doFit_glmmTMB.m