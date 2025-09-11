%% Experiment 4: random semi-positive definite covariance, same across
%                clusters, only subject effect, missing observations:
%                glmmTMB fitting
dirWork    = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/exp004_randCov_same_FSE_nosAge_null';
dirMATLAB  = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/matlabruntime_R2023a_Update8/R2023a';
dirFEMAApp = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/caller_FEMAstandaloneApplication';
nameApp    = 'run_caller_FEMA.sh';
listExp    = dir(fullfile(dirWork, '0*'));

% Analysis settings
niter          = 1;
nbins          = 20;
RandomEffects  = 'F,S,E';
SingleOrDouble = 'double';

% For each of them, go in, make list of repeats, and call the compiled FEMA function
clus = parpool(50);
for idx = 1:length(listExp)
    listReps = dir(fullfile(dirWork, listExp(idx).name, 'rep*file_X.mat'));
    currExp  = listExp(idx).name;
    parfor reps  = 1:length(listReps)
        inDir    = fullfile(dirWork, currExp);
        basename = strrep(listReps(reps).name, '_file_X.mat', '');

        %% Variables for the compiled app
        file_X     = fullfile(inDir, [basename, '_file_X.mat']);
        file_ymat  = fullfile(inDir, [basename, '_file_ymat.mat']);
        dir_output = inDir;
        outPrefix  = ['FEMA_compiled-us-', basename];

        % Prepare command
        command  = ['sh ', fullfile(dirFEMAApp, nameApp), ' ', dirMATLAB, ' fit ', ...
                    file_X, ' ', file_ymat, ' ', dir_output, ' ', outPrefix, ' ', ...
                    'niter ', num2str(niter), ' ', 'nbins ', num2str(nbins), ' ', ...
                    'CovType ', 'unstructured', ' ', 'RandomEffects ', RandomEffects, ' ', ...
                    'SingleOrDouble ', SingleOrDouble];
        system(command);

        % Now repeat for compound symmetry
        outPrefix  = ['FEMA_compiled-cs-', basename];

        % Prepare command
        command  = ['sh ', fullfile(dirFEMAApp, nameApp), ' ', dirMATLAB, ' fit ', ...
                    file_X, ' ', file_ymat, ' ', dir_output, ' ', outPrefix, ' ', ...
                    'niter ', num2str(niter), ' ', 'nbins ', num2str(nbins), ' ', ...
                    'CovType ', 'analytical', ' ', 'RandomEffects ', RandomEffects, ' ', ...
                    'SingleOrDouble ', SingleOrDouble];
        system(command);
    end
end