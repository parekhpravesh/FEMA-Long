% Examine computational time as a function of number of observations
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/FEMA/');
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/cmig_tools_utils/matlab/');
dirWork = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/exp005_randCov_same_FSE';
dirOut  = fullfile(dirWork, 'results_timeit_randCov_FSE');

if not(exist(dirOut, 'dir'))
    mkdir(dirOut);
end
listExp = dir(fullfile(dirWork, '*-nObs-*'));

% How many parallel jobs to run?
numWorkers = 32;
numThreads = 2;

% How many repeats?
nRepeats = 5;

%% Initialize
timer_FEMA_parallel = zeros(length(listExp), nRepeats);

%% Some settings
niter         = 1;
nbins         = 0;
contrasts     = [];
pihatmat      = [];
CovType       = 'unstructured';

%% Warm  up code
idx      = 1;
reps     = 1;
listReps = dir(fullfile(dirWork, listExp(idx).name, 'rep*file_X.mat'));
currExp  = listExp(idx).name;

inDir    = fullfile(dirWork, currExp);
basename = strrep(listReps(reps).name, '_file_X.mat', '');

file_X    = fullfile(inDir, [basename, '_file_X.mat']);
file_ymat = fullfile(inDir, [basename, '_file_ymat.mat']);

load(file_X, 'X', 'iid', 'eid', 'fid', 'agevec');
load(file_ymat, 'ymat');
FEMA_fit(X, iid, eid, fid, agevec, ymat, niter, contrasts, nbins, pihatmat, ...
         'CovType', 'unstructured', 'RandomEffects', {'F', 'S', 'E'},       ...
         'SingleOrDouble', 'double', 'returnReusable', true);

%% Create pool
local            = parcluster('local');
local.NumThreads = numThreads;
pool             = local.parpool(numWorkers);

counter = 1;
for idx = 1:length(listExp)
    currExp  = listExp(idx).name;
    listReps = dir(fullfile(dirWork, currExp, 'rep*file_X.mat'));
    inDir    = fullfile(dirWork, currExp);

    % Repeat a bunch of times
    for reps = 1:length(listReps)
        % Load data
        basename  = strrep(listReps(reps).name, '_file_X.mat', '');
        file_X    = fullfile(inDir, [basename, '_file_X.mat']);
        file_ymat = fullfile(inDir, [basename, '_file_ymat.mat']);

        load(file_X, 'X', 'iid', 'eid', 'fid', 'agevec');
        load(file_ymat, 'ymat');

        %% Timing - parallel
        % Run analysis - don't save anything except reusableVars
        [~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, reusableVars] =     ...
        FEMA_fit(X, iid, eid, fid, agevec, ymat, niter, contrasts, nbins, pihatmat,   ...
                 'CovType', CovType, 'RandomEffects', {'F', 'S', 'E'}, 'doPar', true, ...
                 'returnReusable', true);

        timer_FEMA_parallel(idx,reps) = reusableVars.time;
    end
end
delete(pool);

%% Save timing for parallel computing
save(fullfile(dirOut, 'Timing_parallel.mat'), 'timer_FEMA_parallel', 'listExp', 'numWorkers', 'numThreads');