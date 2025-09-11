%% For a given unstructured variance, simulate data and recover parameters
% Experiment 5: random semi-positive definite covariance, same across
%               clusters, subject and family effect, missing observations
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/FEMA/');
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/cmig_tools_utils/matlab/');
dirWork = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled';
dirOut  = fullfile(dirWork, 'exp005_randCov_same_FSE');

if not(exist(dirOut, 'dir'))
    mkdir(dirOut);
end

%% Settings
var_noise  = 0.15;
var_subj   = 0.30;
var_family = 0.20;
var_FFX    = 0.35;
var_RFX    = var_subj + var_family;

% Make a grid
[all_subj, all_family, all_FFX, all_noise] = ndgrid(var_subj, var_family, var_FFX, var_noise);

% % Overall grid
% gridVals = [all_subj(:), all_family(:), all_FFX(:), all_noise(:)];
% 
% % Only keep values where sum == 1, i.e., total variance is 1
% % Floating point trash leads to some values being eliminated - use round
% gridVals = gridVals(round(sum(gridVals(:,1:4),2),10) == 1, :);

% Range for beta coefficients
betaLow   = -0.2;
betaHigh  = 0.2;

% How many X variables do we want? Total = 50
nXvars    = 50;

% Number of y variables
nyVars = round(logspace(0,4,10));

% Total number of visits
numVisits = 5;

% Approximate total number of unique individuals
nIndividuals = round(logspace(3,5,10));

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

%% Make a grid
[all_nObservations, all_nyVars] = ndgrid(nIndividuals, nyVars);

% Overall grid
gridVals = [all_nObservations(:), all_nyVars(:)];

%% Generate a large number of seeds
rng(10000, 'twister');
nRepeats = 5;
allSeeds = randperm(20250306, length(nIndividuals) * length(nyVars) * nRepeats * 10);
allSeeds = reshape(allSeeds, [length(gridVals), nRepeats, 10]);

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
    % Current number of individuals
    curr_nObservations = gridVals(idx,1);

    % Current number of y variables
    curr_nyVars = gridVals(idx,2);

    %% Output folder for this simulation setting
    outDir = [num2str(idx, '%03d'), '-nObs-',   num2str(curr_nObservations, '%06d'), ...
                                    '-nyVars-', num2str(curr_nyVars, '%05d')];
    if not(exist(fullfile(dirOut, outDir), 'dir'))
        mkdir(fullfile(dirOut, outDir));
    end

    %% Do repeats
    parfor repeats = 1:nRepeats
        exp005_doSimulation(allSeeds(idx, repeats, :), numVisits, curr_nObservations, maxNumInFamily, nXvars, curr_nyVars, ...
                            var_RFX, var_family, var_subj, var_noise, var_FFX, meanAges, stdAges, betaHigh, betaLow, repeats, dirOut, outDir);
    end 
end
delete(clus);
clear clus
%% Save everything
% save(fullfile(dirOut, 'allVars.mat'));