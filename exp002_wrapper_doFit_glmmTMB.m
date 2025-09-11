%% Experiment 1: random semi-positive definite covariance, same across
%                clusters, only subject effect, missing observations:
%                glmmTMB fitting
dirWork = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/exp002_randCov_same_FSE';
RScript = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/scripts/exp002_doFit_glmmTMB.R';
listExp = dir(fullfile(dirWork, '0*'));

% For each of them, go in, make list of repeats, and call the R function
clus = parpool(50);
for idx = 1:length(listExp)
    listReps = dir(fullfile(dirWork, listExp(idx).name, 'rep*file_X.mat'));
    currExp  = listExp(idx).name;
    parfor reps  = 1:length(listReps)
        inDir    = fullfile(dirWork, currExp);
        basename = strrep(listReps(reps).name, '_file_X.mat', '');
        writeLoc = fullfile(dirWork, currExp);
        command  = ['Rscript ', RScript, ' ', inDir, ' ', basename, ' ', writeLoc];
        system(command);
    end
end