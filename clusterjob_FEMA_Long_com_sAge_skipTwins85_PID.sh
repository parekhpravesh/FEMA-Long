#!/bin/bash
# Job name:
#SBATCH --job-name=sAge_com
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
set -o errexit # exit on errors

# Set names
MCRROOT="/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/matlabruntime_R2023a_Update8/R2023a"
APPROOT="/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/caller_FEMAstandaloneApplication"
APPNAME="run_caller_FEMA.sh"

# Some more definitions
dirData="/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_sAge_skipTwin85_PID"
dirGRM="/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/data_MoBa"
dirGenetics="/ess/p697/data/durable/genotype/MoBaPsychGen_v1"
filePLINK="MoBaPsychGen_v1-ec-eur-batch-basic-qc"
OUTDIR="/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_sAge_skipTwin85_PID/results_FEMA_compiled"

# Make output directory
if [ ! -d $dirOutput ]; then
  mkdir -p $dirOutput
fi

# Inputs for FEMA_fit
XNAME="${dirData}/file_X.mat"
YNAME="${dirData}/file_ymat.mat"
BFNAME="${dirData}/file_basisFunctions.mat"
OUTPREFIX="FEMA-sAge"
GRMFILE="${dirGRM}/GRMData_FEMA.dat"

# Build and run command
CMD="sh ${APPROOT}/${APPNAME} ${MCRROOT} fit $XNAME $YNAME $OUTDIR $OUTPREFIX niter 1 nbins 20 CovType unstructured RandomEffects F,A,S,E SingleOrDouble double GRMfile $GRMFILE saveDesignMatrix true"
$CMD

# Prepare to run GWAS
FNAME_PLINK="${dirGenetics}/${filePLINK}"
FNAME_FEMA="${OUTDIR}/${OUTPREFIX}_estimates.mat"
OUTPREFIX="FEMA-Long-sAge_Chunk-"

# Build and run command
CMD="sh ${APPROOT}/${APPNAME} ${MCRROOT} fit_GWAS $FNAME_PLINK $FNAME_FEMA long_interact $OUTDIR $OUTPREFIX file_basisFunc $BFNAME appendMainEffect false splitBy snp chunkSize 5000 meanImpute true roundOff false doCoeffCovar true SingleOrDouble double doPar true numWorkers 20 numThreads 6"
$CMD