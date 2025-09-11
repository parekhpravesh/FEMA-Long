%% For a given unstructured variance, simulate data and recover parameters
% Experiment 2: random semi-positive definite covariance, same across
%               clusters, subject and family effect, missing observations
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/FEMA/');
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/cmig_tools_utils/matlab/');
dirWork = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled';
dirOut  = fullfile(dirWork, 'exp002_randCov_same_FSE');

if not(exist(dirOut, 'dir'))
    mkdir(dirOut);
end

%% Settings
var_noise  = 0.1:0.1:0.9;
var_subj   = 0.1:0.1:0.9;
var_family = 0.1:0.1:0.9;
var_FFX    = 0.1:0.1:0.9;

% Make a grid
[all_subj, all_family, all_FFX, all_noise] = ndgrid(var_subj, var_family, var_FFX, var_noise);

% Overall grid
gridVals = [all_subj(:), all_family(:), all_FFX(:), all_noise(:)];

% Only keep values where sum == 1, i.e., total variance is 1
% Floating point trash leads to some values being eliminated - use round
gridVals = gridVals(round(sum(gridVals(:,1:4),2),10) == 1, :);

% Range for beta coefficients
betaLow   = -0.2;
betaHigh  = 0.2;

% How many X variables do we want? Total = 15
nXvars    = 15;

% Number of y variables
nyVars = 1;

% Total number of visits
numVisits = 5;

% Approximate total number of unique individuals
nIndividuals = 5000;

% Maximum number of individuals in a family
maxNumInFamily = 5;

% Maximum number of observations
maxObservations = 20000;

% Probability of repeated measurements existing
eventProb = [0.95, 0.7, 0.8, 0.6, 0.75];

% For age, mean and standard deviations (in days)
meanAges = [0, 60, 180, 240, 365];
stdAges  = [0, 10, 12,  14,  15];

% Max itertions for nearestSPD converge
maxIter = 1000;

% Random effects
RandomEffects = {'F', 'S'};

%% Generate a large number of seeds
rng(100, 'twister');
nRepeats = 50;
allSeeds = randperm(20250115, nRepeats * length(gridVals) * 100);
allSeeds = reshape(allSeeds, [length(gridVals), nRepeats, 100]);

%% Save everything as settings variables
globalSettings.var_noise    = var_noise;
globalSettings.var_subjs    = var_subj;
globalSettings.var_family   = var_family;
globalSettings.var_noise    = var_noise;
globalSettings.gridVals     = gridVals;
globalSettings.betaLow      = betaLow;
globalSettings.betaHigh     = betaHigh;
globalSettings.nXvars       = nXvars;
globalSettings.nyVars       = nyVars;
globalSettings.numVisits    = numVisits;
globalSettings.nIndividuals = nIndividuals;
globalSettings.eventProb    = eventProb;
globalSettings.meanAges     = meanAges;
globalSettings.stdAges      = stdAges;
globalSettings.nRepeats     = nRepeats;
globalSettings.allSeeds     = allSeeds;

%% Create parallel pool
clus = parpool(50);
for idx  = 1:length(gridVals)
    %% Settings for this simulation - same across repeats
    curr_var_subj   = gridVals(idx,1);
    curr_var_family = gridVals(idx,2);
    curr_var_FFX    = gridVals(idx,3);
    curr_var_eps    = gridVals(idx,4);
    curr_var_RFX    = curr_var_family + curr_var_subj;

    %% Output folder for this simulation setting
    outDir = [num2str(idx, '%03d'), '-varSub-', num2str(curr_var_subj, '%.2f'), '-varFam-', num2str(curr_var_family, '%.2f'), '-varRFX-', num2str(curr_var_RFX, '%.2f'), ...
                                    '-varFFX-', num2str(curr_var_FFX,  '%.2f'), '-varEPS-', num2str(curr_var_eps, '%.2f')];
    if not(exist(fullfile(dirOut, outDir), 'dir'))
        mkdir(fullfile(dirOut, outDir));
    end

    %% Do repeats
    parfor repeats = 1:nRepeats
        exp002_doSimulation(allSeeds(idx, repeats, :), numVisits, nIndividuals, maxNumInFamily, maxObservations, nXvars, nyVars, ...
                            curr_var_RFX, curr_var_family, curr_var_subj, curr_var_eps, curr_var_FFX, meanAges, stdAges, betaHigh, betaLow, repeats, dirOut, outDir);
    end 
end
delete(clus);
clear clus
%% Save everything
% save(fullfile(dirOut, 'allVars.mat'));