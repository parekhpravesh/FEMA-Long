%% Summarize results from experiment 5 - timing
rootDir = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled';
outDir  = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/summary';

%% Process glmmTMB - with control
opts = detectImportOptions(fullfile(rootDir, 'exp005_randCov_same_FSE', 'glmmTMB', 'timeit_glmmTMB_control.csv'));
opts.VariableTypes(not(cellfun(@isempty, regexpi(opts.VariableNames, '^T')))) = {'double'};

results_glmmTMB_ctrl = readtable(fullfile(rootDir, 'exp005_randCov_same_FSE', 'glmmTMB', 'timeit_glmmTMB_control.csv'), opts);
locEmpty        = isnan(results_glmmTMB_ctrl.T1);
results_glmmTMB_ctrl(locEmpty,:) = [];

startLoc        = cell2mat(regexpi(results_glmmTMB_ctrl.Model, 'nObs-', 'end'));
endLoc          = cell2mat(regexpi(results_glmmTMB_ctrl.Model, '-nyVars-'));
nObs            = zeros(height(results_glmmTMB_ctrl),1);
for ii = 1:height(results_glmmTMB_ctrl)
    nObs(ii,1) = str2double(results_glmmTMB_ctrl.Model{ii}((startLoc(ii)+1):(endLoc(ii)-1)));
end

% Sort results in the right order of increasing number of observations
[a, b]          = sort(nObs);
results_glmmTMB_ctrl = results_glmmTMB_ctrl(b, :);
results_glmmTMB_ctrl.nObs = nObs(b);

%% Process glmmTMB - without control (default)
opts = detectImportOptions(fullfile(rootDir, 'exp005_randCov_same_FSE', 'glmmTMB', 'timeit_glmmTMB_default.csv'));
opts.VariableTypes(not(cellfun(@isempty, regexpi(opts.VariableNames, '^T')))) = {'double'};

results_glmmTMB_default = readtable(fullfile(rootDir, 'exp005_randCov_same_FSE', 'glmmTMB', 'timeit_glmmTMB_default.csv'), opts);
locEmpty        = isnan(results_glmmTMB_default.T1);
results_glmmTMB_default(locEmpty,:) = [];

startLoc                = cell2mat(regexpi(results_glmmTMB_default.Model, 'nObs-', 'end'));
endLoc                  = cell2mat(regexpi(results_glmmTMB_default.Model, '-nyVars-'));
nObs                    = zeros(height(results_glmmTMB_default),1);
for ii = 1:height(results_glmmTMB_default)
    nObs(ii,1) = str2double(results_glmmTMB_default.Model{ii}((startLoc(ii)+1):(endLoc(ii)-1)));
end

% Sort results in the right order of increasing number of observations
[a, b]          = sort(nObs);
results_glmmTMB_default = results_glmmTMB_default(b, :);
results_glmmTMB_default.nObs = nObs(b);

%% Get FEMA results
load(fullfile(rootDir, 'exp005_randCov_same_FSE', 'results_timeit_randCov_FSE', 'Timing_parallel.mat'), 'timer*');
load(fullfile(rootDir, 'exp005_randCov_same_FSE', 'results_timeit_randCov_FSE', 'Timing_serial.mat'), 'timer*');

%% Get global settings
load(fullfile(rootDir, 'exp005_randCov_same_FSE', 'results_timeit_randCov_FSE', 'Timing_parallel.mat'), 'listExp');
listExp_parallel = listExp;
clear listExp

load(fullfile(rootDir, 'exp005_randCov_same_FSE', 'results_timeit_randCov_FSE',  'Timing_serial.mat'), 'listExp');
listExp_serial = listExp;
clear listExp

%% Experimental detail
all_nObs   = cellfun(@(x) str2double(x(regexpi(x, 'nObs', 'end')+2:regexpi(x, 'nObs', 'end')+7)), {listExp_serial(:).name}');
all_nyVars = cellfun(@(x) str2double(x(regexpi(x, 'nyVars', 'end')+2:regexpi(x, 'nyVars', 'end')+6)), {listExp_serial(:).name}');

%% Save
clear a b ii opts endLoc locEmpty rootDir startLoc
save(fullfile(outDir, 'summary_exp005_randCov_same_FSE.mat'));