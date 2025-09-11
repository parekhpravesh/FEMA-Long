% Could not process: 023-varSub-0.40-varFam-0.20-varRFX-0.60-varEPS-0.40, rep0550-023-varSub-0.40-varFam-0.20-varRFX-0.60-varEPS-0.40_file_X.mat
dirWork    = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/exp004_randCov_same_FSE_nosAge_null';
dirMATLAB  = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/matlabruntime_R2023a_Update8/R2023a';
dirFEMAApp = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/caller_FEMAstandaloneApplication';
nameApp    = 'run_caller_FEMA.sh';

% Analysis settings
niter          = 1;
nbins          = 20;
RandomEffects  = 'F,S,E';
SingleOrDouble = 'double';

currExp  = '023-varSub-0.40-varFam-0.20-varRFX-0.60-varEPS-0.40';
basename = strrep('rep0550-023-varSub-0.40-varFam-0.20-varRFX-0.60-varEPS-0.40_file_X.mat', '_file_X.mat', '');
inDir    = fullfile(dirWork, currExp);

% Variables for the compiled app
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

%% Second
% Could not process: 025-varSub-0.20-varFam-0.40-varRFX-0.60-varEPS-0.40, rep0720-025-varSub-0.20-varFam-0.40-varRFX-0.60-varEPS-0.40_file_X.mat
currExp  = '025-varSub-0.20-varFam-0.40-varRFX-0.60-varEPS-0.40';
basename = strrep('rep0720-025-varSub-0.20-varFam-0.40-varRFX-0.60-varEPS-0.40_file_X.mat', '_file_X.mat', '');
inDir    = fullfile(dirWork, currExp);

% Variables for the compiled app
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