#!/bin/bash
# Job name:
#SBATCH --job-name=mainAge_act
#
# Project:
#SBATCH --account=p697 --partition=bigmem
#
# Wall clock limit:
#SBATCH --time=40:00:00
#
# Max memory usage:
#SBATCH --mem-per-cpu=30G
#
# Number of cores:
#SBATCH --cpus-per-task=128

## Set up job environment:
module purge   # clear any inherited modules
module load MATLAB/2023a
set -o errexit # exit on errors

## Do some work:
cd /ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/scripts
matlab -nodisplay -nosplash -nodesktop < run_FEMA_Long_act_mainAge_skipTwins85_PID.m