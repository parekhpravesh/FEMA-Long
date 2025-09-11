function exp001_doSimulation(allSeeds, numVisits, nIndividuals, maxObservations,        ...
                             nXvars, nyVars, curr_var_subj, curr_var_eps, curr_var_FFX, ...
                             meanAges, stdAges, betaHigh, betaLow, repeats, dirOut, outDir)
counter = 1;
maxIter = 100;

%% Generate covariance matrix
while true
    % Set seed
    currSeed = allSeeds(counter);
    rng(currSeed, 'twister');

    %% Arbitrary covariance matrix
    allVariances   = rand(numVisits, 1);
    allCovariances = randn((numVisits * (numVisits - 1))/2, 1);

    % Diagonal and off-diagonal locations
    locsDiagonal = 1:numVisits+1:numVisits^2;
    locsOffDiag  = find(tril(ones(numVisits), -1));

    % Put together as a full matrix
    varCovarMatrix = zeros(numVisits);
    varCovarMatrix(locsDiagonal) = allVariances;
    varCovarMatrix(locsOffDiag)  = allCovariances;

    % Make symmetric, followed by semipositive definite
    varCovarMatrix = tril(varCovarMatrix, -1) + varCovarMatrix.';
    [varCovarMatrix, converge] = nearestSPD_timeout(varCovarMatrix, maxIter);

    if ~converge
        % warning(['Could not create SPD matrix for: ', num2str(idx), ' Repeat: ', num2str(repeats), '; ', num2str(counter), '/', num2str(nRepeats * length(gridVals))]);
        counter = counter + 1;
    else
        break;
    end
end

%% Simulate IDs
% Genereate IDs - let all IDs be generated at this point
iid_int = sort(repmat(1:nIndividuals, 1, numVisits));
% iid_int = sort(randsample(repmat(1:nObservations, 1, nRepObservations), nObservations));

% Generate individual IDs
iid = cell(size(iid_int));
for i=1:length(iid_int)
    iid{i}=sprintf('I%i', iid_int(i));
end

% Generate event IDs
% allEvents = cellstr(num2str((1:numVisits)'));
allEvents = (1:numVisits)';
eid       = repmat(allEvents, nIndividuals, 1);
% eid = cellstr(repmat(num2str((1:numVisits)'), nIndividuals, 1));

% Since this is SE model, make FID = IID
fid = iid;

%% Now, annihilate vists
toKeep   = randperm(length(iid), maxObservations);
toDelete = setdiff(1:length(iid), toKeep);
% toDelete  = cell(numVisits, 1);
% for vis = 1:numVisits
%     act = eid == vis;
%     % act = strcmpi(eid, num2str(vis));
%     loc = find(act);
%     toDelete{vis} = loc(randperm(sum(act), floor(sum(act) * (1-eventProb(vis)))));
% end
% toDelete = vertcat(toDelete{:});
eid(toDelete) = [];
iid(toDelete) = [];
fid(toDelete) = [];

% Additionally create timepoint variable
% timepoint = str2double(eid);
timepoint = eid;

%% Simulate age for each ID, each event
allIDs   = unique(iid, 'stable');
agevec   = zeros(length(iid), 1);
count    = 1;
for i = 1:length(allIDs)
    % whichEvents = str2double(eid(strcmpi(iid, allIDs{i})));
    whichEvents = eid(strcmpi(iid, allIDs{i}));
    howMany     = length(whichEvents);
    agevec(count:count+howMany-1) = floor(stdAges(whichEvents) .* randn(1, 1) + meanAges(whichEvents));
    count = count + howMany;
end

% Sanity check
% figure;
% hold on
% for ii = 1:5
%     histogram(agevec(strcmpi(eid, num2str(ii))));
% end

%% Create clusterinfo
% Family ID is the same as subject ID since there is no family structure
clusterinfo       = FEMA_parse_family(iid, eid, iid, agevec, [], 'RandomEffects', {'S', 'E'});

%% Create spline basis
knots             = meanAges;
basisFunction     = createBasisFunctions(agevec, knots, 'nsk', [], 'svd');

%% Simulate fixed effects
% How many additional X variables do we need to create beyond intercept and
% the basis functions?
remX   = nXvars - (size(basisFunction, 2) + 1);
otherX = randn(length(iid),remX);

% Put all X variables together
X         = [ones(length(iid), 1), basisFunction, otherX];
colnames  = [{'Intercept'}, strrep(strcat({'Basis_'}, num2str((1:size(basisFunction,2))')), ' ', '')', strrep(strcat({'Other_'}, num2str((1:size(otherX,2))')), ' ', '')'];

eff_FFX   = betaLow + (betaHigh - betaLow) .* rand(nXvars, 1);
y_FFX     = X * eff_FFX;
locIC     = false(size(X,2),1);
locIC(1)  = true;

% Mean center and scale by standard deviation
std_FFX  = std(y_FFX);
mean_FFX = mean(y_FFX);

% Standardize FFX_y: both mean centering and standardizing
y_FFX = (y_FFX - mean_FFX)./ std_FFX;
y_FFX = sqrt(curr_var_FFX)' .* y_FFX;

% Update effect sizes
mod_FFX            = eff_FFX;
mod_FFX(~locIC, :) = mod_FFX(~locIC,:) ./ std_FFX;
mod_FFX(locIC,  :) = (mod_FFX(locIC,:) - mean_FFX) ./ std_FFX;
mod_FFX            = sqrt(curr_var_FFX)' .* mod_FFX;

%% Repeated measurements - same effect across subjects
y_RFX   = zeros(length(iid), 1);
V_L     = cell(length(clusterinfo),1);
V_LL    = zeros(length(allEvents), length(allEvents), length(clusterinfo));
for fi  = 1:length(clusterinfo)
    [a, b]  = ismember(eid(clusterinfo{fi}.jvec_fam), allEvents);
    V_L{fi} = varCovarMatrix(b, b);
    tmp = NaN(length(allEvents));
    tmp(b,b) = V_L{fi};
    V_LL(:,:,fi) = tmp;
    % V_L{fi} = nearestSPD(varCovarMatrix(b, b));
    y_RFX(clusterinfo{fi}.jvec_fam,:) = sqrt(curr_var_subj) .* mvnrnd(zeros(length(clusterinfo{fi}.jvec_fam), 1), double(V_L{fi}), nyVars)';
end

%% Noise
noise   = rand(length(iid),  1);
noise   = (noise - mean(noise))./std(noise);
noise   = noise .* sqrt(curr_var_eps)';

%% Put phenotype together
ymat = y_RFX + y_FFX + noise;

%% Save everything
toSave = ['rep', num2str(repeats, '%03d'), '-', outDir];

% File_X
save(fullfile(dirOut, outDir, [toSave, '_file_X.mat']), 'X', 'fid', 'iid', 'eid', 'agevec', 'colnames');

% File_ymat
save(fullfile(dirOut, outDir, [toSave, '_file_ymat.mat']), 'ymat', 'iid', 'eid');

% File with settings
save(fullfile(dirOut, outDir, [toSave, '_file_settings.mat']), 'curr*', 'mod*', 'V_L', 'eff*', 'repeats', 'counter', ...
    'basisFunction', 'knots', 'varCovarMatrix', 'allVariances', 'allCovariances', 'V_LL');

% save(fullfile(dirOut, outDir, toSave), 'y*', 'noise', 'curr*', 'mod*', 'V_L', 'eid', 'iid', 'allEvents', 'eff*', 'repeats', 'globalSettings', 'counter',...
%                                        'X', 'X_names', 'basisFunction', 'knots', 'varCovarMatrix', 'allVariances', 'allCovariances', 'timepoint', 'agevec', 'V_LL');

%% Create a table for glmmTMB
% These files take lot more disk space - ignore and read mat files
% in R using the R.matlab package
% workTable = cell2table([num2cell([X, ymat]), iid', num2cell(eid), num2cell(timepoint)], 'VariableNames', [colnames, {'y', 'IID', 'eid', 'timepoint'}]);
% writetable(workTable, fullfile(dirOut, outDir, [toSave, '.csv']));