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
# module purge   # clear any inherited modules
# module load MATLAB/2023a
set -o errexit # exit on errors

## Do some work:
# Make a list of files to go over
cd /ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/exp005_randCov_same_FSE

# Set names
MCRROOT="/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/matlabruntime_R2023a_Update8/R2023a"
APPROOT="/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/caller_FEMAstandaloneApplication"
APPNAME="run_caller_FEMA.sh"

# Loop over files
for files in */*_file_X.mat; do
    XNAME="$(realpath "$files")"   
    YNAME=${XNAME/_file_X/_file_ymat}
    OUTDIR="$(dirname "$XNAME")"
    TEMP="$(basename "$XNAME")"
    PREFIX="${TEMP/_file_X.mat/_parallel}"
    CMD="sh ${APPROOT}/${APPNAME} ${MCRROOT} fit $XNAME $YNAME $OUTDIR $PREFIX niter 1 nbins 20 CovType unstructured RandomEffects F,S,E SingleOrDouble double doPar true numWorkers 32 numThreads 2"
    $CMD
done