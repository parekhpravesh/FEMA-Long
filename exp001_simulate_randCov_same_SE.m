%% For a given unstructured variance, simulate data and recover parameters
% Experiment 1: random semi-positive definite covariance, same across
%               clusters, only subject effect, missing observations
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/FEMA/');
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/cmig_tools_utils/matlab/');
dirWork = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled';
dirOut  = fullfile(dirWork, 'exp001_randCov_same_SE');

if not(exist(dirOut, 'dir'))
    mkdir(dirOut);
end

%% Settings
var_noise = 0.1:0.1:0.9;
var_subj  = 0.1:0.1:0.9;
var_FFX   = 0.1:0.1:0.9;

% Make a grid
[all_subj, all_FFX, all_noise] = ndgrid(var_subj, var_FFX, var_noise);

% Overall grid
gridVals = [all_subj(:), all_FFX(:), all_noise(:)];

% Only keep values where sum == 1, i.e., total variance is 1
% Deal with floating point trash
gridVals = gridVals(round(sum(gridVals(:,1:3),2),10) == 1, :);

% Range for beta coefficients
betaLow   = -0.2;
betaHigh  = 0.2;

% How many X variables do we want? Total = 15
nXvars = 15;

% Number of y variables
nyVars = 1;

% Total number of visits
numVisits = 5;

% Approximate total number of unique individuals
nIndividuals = 5000;

% Maximum number of observations
maxObservations = 20000;

% Probability of repeated measurements existing
eventProb = [0.95, 0.7, 0.8, 0.6, 0.75];

% For age, mean and standard deviations (in days)
meanAges = [0, 60, 180, 240, 365];
stdAges  = [0, 10, 12,  14,  15];

% Max itertions for nearestSPD converge
maxIter = 1000;

%% Generate a large number of seeds
rng(100, 'twister');
nRepeats = 50;
allSeeds = randperm(20250113, nRepeats * length(gridVals) * 100);
allSeeds = reshape(allSeeds, [length(gridVals), nRepeats, 100]);

%% Save everything as settings variables
globalSettings.var_noise    = var_noise;
globalSettings.var_subjs    = var_subj;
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

%% Create simulations
% counter  = 1;
for idx = 1:length(gridVals)
    %% Settings for this simulation - same across repeats
    curr_var_subj = gridVals(idx,1);
    curr_var_FFX  = gridVals(idx,2);
    curr_var_eps  = gridVals(idx,3);

    %% Output folder for this simulation setting
    outDir = [num2str(idx, '%03d'), '-varRFX-', num2str(curr_var_subj, '%.2f'), '-varFFX-', num2str(curr_var_FFX, '%.2f'), '-varEPS-', num2str(curr_var_eps, '%.2f')];
    if not(exist(fullfile(dirOut, outDir), 'dir'))
        mkdir(fullfile(dirOut, outDir));
    end

    %% Do repeats
    parfor repeats = 1:nRepeats
        exp001_doSimulation(allSeeds(idx, repeats, :), numVisits, nIndividuals, maxObservations, ...
                            nXvars, nyVars, curr_var_subj, curr_var_eps, curr_var_FFX, meanAges, ...
                            stdAges, betaHigh, betaLow, repeats, dirOut, outDir);
    end
end
delete(clus);
clear clus

    % Repeat a bunch of times
    % for repeats = 1:nRepeats

        % while true
        %     % Set seed
        %     currSeed = allSeeds(counter);
        %     rng(currSeed, 'twister');
        % 
        %     %% Arbitrary covariance matrix
        %     allVariances   = rand(numVisits, 1);
        %     allCovariances = randn((numVisits * (numVisits - 1))/2, 1);
        % 
        %     % Diagonal and off-diagonal locations
        %     locsDiagonal = 1:numVisits+1:numVisits^2;
        %     locsOffDiag  = find(tril(ones(numVisits), -1));
        % 
        %     % Put together as a full matrix
        %     varCovarMatrix = zeros(numVisits);
        %     varCovarMatrix(locsDiagonal) = allVariances;
        %     varCovarMatrix(locsOffDiag)  = allCovariances;
        % 
        %     % Make symmetric, followed by semipositive definite
        %     varCovarMatrix = tril(varCovarMatrix, -1) + varCovarMatrix.';
        %     [varCovarMatrix, converge] = nearestSPD_timeout(varCovarMatrix, maxIter);
        % 
        %     if ~converge
        %         warning(['Could not create SPD matrix for: ', num2str(idx), ' Repeat: ', num2str(repeats), '; ', num2str(counter), '/', num2str(nRepeats * length(gridVals))]);
        %         counter = counter + 1;
        %     else
        %         break;
        %     end
        % end
        % 
        % %% Simulate IDs
        % % Genereate IDs - let all IDs be generated at this point
        % iid_int = sort(repmat(1:nIndividuals, 1, numVisits));
        % % iid_int = sort(randsample(repmat(1:nObservations, 1, nRepObservations), nObservations));
        % 
        % % Generate individual IDs
        % iid = cell(size(iid_int));
        % for i=1:length(iid_int)
        %     iid{i}=sprintf('I%i', iid_int(i));
        % end
        % 
        % % Generate event IDs
        % % allEvents = cellstr(num2str((1:numVisits)'));
        % allEvents = (1:numVisits)';
        % eid       = repmat(allEvents, nIndividuals, 1);
        % % eid = cellstr(repmat(num2str((1:numVisits)'), nIndividuals, 1));
        % 
        % % Since this is SE model, make FID = IID
        % fid = iid;
        % 
        % %% Now, annihilate vists
        % toKeep   = randperm(length(iid), maxObservations);
        % toDelete = setdiff(1:length(iid), toKeep);
        % % toDelete  = cell(numVisits, 1);
        % % for vis = 1:numVisits
        % %     act = eid == vis;
        % %     % act = strcmpi(eid, num2str(vis));
        % %     loc = find(act);
        % %     toDelete{vis} = loc(randperm(sum(act), floor(sum(act) * (1-eventProb(vis)))));
        % % end
        % % toDelete = vertcat(toDelete{:});
        % eid(toDelete) = [];
        % iid(toDelete) = [];
        % 
        % % Additionally create timepoint variable
        % % timepoint = str2double(eid);
        % timepoint = eid;
        % 
        % %% Simulate age for each ID, each event
        % allIDs   = unique(iid, 'stable');
        % agevec   = zeros(length(iid), 1);
        % count    = 1;
        % for i = 1:length(allIDs)
        %     % whichEvents = str2double(eid(strcmpi(iid, allIDs{i})));
        %     whichEvents = eid(strcmpi(iid, allIDs{i}));
        %     howMany     = length(whichEvents);
        %     agevec(count:count+howMany-1) = floor(stdAges(whichEvents) .* randn(1, 1) + meanAges(whichEvents));
        %     count = count + howMany;
        % end
        % 
        % % Sanity check
        % % figure;
        % % hold on
        % % for ii = 1:5
        % %     histogram(agevec(strcmpi(eid, num2str(ii))));
        % % end
        % 
        % %% Create clusterinfo
        % % Family ID is the same as subject ID since there is no family structure
        % clusterinfo       = FEMA_parse_family(iid, eid, iid, agevec, [], 'RandomEffects', {'S', 'E'});
        % 
        % %% Create spline basis
        % knots             = meanAges;
        % basisFunction     = createBasisFunctions(agevec, knots, 'nsk', [], 'svd');
        % 
        % %% Simulate fixed effects
        % % How many additional X variables do we need to create beyond intercept and
        % % the basis functions?
        % remX   = nXvars - (size(basisFunction, 2) + 1);
        % otherX = randn(length(iid),remX);
        % 
        % % Put all X variables together
        % X         = [ones(length(iid), 1), basisFunction, otherX];
        % colnames  = [{'Intercept'}, strrep(strcat({'Basis_'}, num2str((1:size(basisFunction,2))')), ' ', '')', strrep(strcat({'Other_'}, num2str((1:size(otherX,2))')), ' ', '')'];
        % 
        % eff_FFX   = betaLow + (betaHigh - betaLow) .* rand(nXvars, 1);
        % y_FFX     = X * eff_FFX;
        % locIC     = false(size(X,2),1);
        % locIC(1)  = true;
        % 
        % % Mean center and scale by standard deviation
        % std_FFX  = std(y_FFX);
        % mean_FFX = mean(y_FFX);
        % 
        % % Standardize FFX_y: both mean centering and standardizing
        % y_FFX = (y_FFX - mean_FFX)./ std_FFX;
        % y_FFX = sqrt(curr_var_FFX)' .* y_FFX;
        % 
        % % Update effect sizes
        % mod_FFX            = eff_FFX;
        % mod_FFX(~locIC, :) = mod_FFX(~locIC,:) ./ std_FFX;
        % mod_FFX(locIC,  :) = (mod_FFX(locIC,:) - mean_FFX) ./ std_FFX;
        % mod_FFX            = sqrt(curr_var_FFX)' .* mod_FFX;
        % 
        % %% Repeated measurements - same effect across subjects
        % y_RFX   = zeros(length(iid), 1);
        % V_L     = cell(length(clusterinfo),1);
        % V_LL    = zeros(length(allEvents), length(allEvents), length(clusterinfo));
        % for fi  = 1:length(clusterinfo)
        %     [a, b]  = ismember(eid(clusterinfo{fi}.jvec_fam), allEvents);
        %     V_L{fi} = varCovarMatrix(b, b);
        %     tmp = NaN(length(allEvents));
        %     tmp(b,b) = V_L{fi};
        %     V_LL(:,:,fi) = tmp;
        %     % V_L{fi} = nearestSPD(varCovarMatrix(b, b));
        %     y_RFX(clusterinfo{fi}.jvec_fam,:) = sqrt(curr_var_subj) .* mvnrnd(zeros(length(clusterinfo{fi}.jvec_fam), 1), double(V_L{fi}), nyVars)';
        % end
        % 
        % %% Noise
        % noise   = rand(length(iid),  1);
        % noise   = (noise - mean(noise))./std(noise);
        % noise   = noise .* sqrt(curr_var_eps)';
        % 
        % %% Put phenotype together
        % ymat = y_RFX + y_FFX + noise;
        % 
        % %% Save everything
        % toSave = ['rep', num2str(repeats, '%03d'), '-', outDir];
        % 
        % % File_X
        % save(fullfile(dirOut, outDir, [toSave, '_file_X.mat']), 'X', 'fid', 'iid', 'eid', 'agevec', 'colnames');
        % 
        % % File_ymat
        % save(fullfile(dirOut, outDir, [toSave, '_file_ymat.mat']), 'ymat', 'iid', 'eid');
        % 
        % % File with settings
        % save(fullfile(dirOut, outDir, [toSave, '_file_settings.mat']), 'curr*', 'mod*', 'V_L', 'eff*', 'repeats', 'counter', ...
        %                                        'basisFunction', 'knots', 'varCovarMatrix', 'allVariances', 'allCovariances', 'V_LL');
        % 
        % % save(fullfile(dirOut, outDir, toSave), 'y*', 'noise', 'curr*', 'mod*', 'V_L', 'eid', 'iid', 'allEvents', 'eff*', 'repeats', 'globalSettings', 'counter',...
        % %                                        'X', 'X_names', 'basisFunction', 'knots', 'varCovarMatrix', 'allVariances', 'allCovariances', 'timepoint', 'agevec', 'V_LL');
        % 
        % %% Create a table for glmmTMB
        % % These files take lot more disk space - ignore and read mat files
        % % in R using the R.matlab package
        % % workTable = cell2table([num2cell([X, ymat]), iid', num2cell(eid), num2cell(timepoint)], 'VariableNames', [colnames, {'y', 'IID', 'eid', 'timepoint'}]);
        % % writetable(workTable, fullfile(dirOut, outDir, [toSave, '.csv']));

        % %% Update counter (for seeds)
        % disp(['Finished simulating: Simulation: ', num2str(idx), ' Repeat: ', num2str(repeats), '; ', num2str(counter), '/', num2str(nRepeats * length(gridVals))]);
        % counter = counter + 1;
    % end
% end