addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/FEMA/');
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/cmig_tools_utils/matlab/');
dirWork = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/exp004_randCov_same_FSE_nosAge_null';
listExp = dir(fullfile(dirWork, '0*'));

clus = parpool(50);
for idx = 1:length(listExp)
    listReps = dir(fullfile(dirWork, listExp(idx).name, 'rep*file_X.mat'));
    currExp  = listExp(idx).name;
    parfor reps = 1:length(listReps)
        inDir    = fullfile(dirWork, currExp);
        basename = strrep(listReps(reps).name, '_file_X.mat', '');
        writeLoc = fullfile(dirWork, currExp);
        exp004_doFit_FEMA(inDir, basename, writeLoc);
    end
end