function exp005_doSimulation(allSeeds, numVisits, nIndividuals, maxNumInFamily, nXvars, nyVars, ...
                             curr_var_RFX, curr_var_family, curr_var_subj, curr_var_eps, curr_var_FFX, ...
                             meanAges, stdAges, betaHigh, betaLow, repeats, dirOut, outDir)
counter = 1;
maxIter = 100;
allSeeds = squeeze(allSeeds);

while true
    %% Generate covariance matrices
    while true
        % Set seed
        rng(allSeeds(counter), 'twister');
    
        % Arbitrary covariance matrix - subject effect
        allVariances_subj   = rand(numVisits, 1);
        allCovariances_subj = randn((numVisits * (numVisits - 1))/2, 1);
    
        % Diagonal and off-diagonal locations
        locsDiagonal = 1:numVisits+1:numVisits^2;
        locsOffDiag  = find(tril(ones(numVisits), -1));
    
        % Put together as a full matrix
        varCovarMatrix_subj = zeros(numVisits);
        varCovarMatrix_subj(locsDiagonal) = allVariances_subj;
        varCovarMatrix_subj(locsOffDiag)  = allCovariances_subj;
    
        % Make symmetric, followed by semipositive definite
        varCovarMatrix_subj = tril(varCovarMatrix_subj, -1) + varCovarMatrix_subj.';
        [varCovarMatrix_subj, converge] = nearestSPD_timeout(varCovarMatrix_subj, maxIter);
    
        if ~converge
            % warning(['Could not create SPD matrix for: ', num2str(idx), ' Repeat: ', num2str(repeats), '; ', num2str(counter), '/', num2str(nRepeats * length(gridVals))]);
            counter = counter + 1;
        else
            break;
        end
    end
    
    while true
        % Arbitrary covariance matrix - family effect
        allVariances_family   = rand(numVisits, 1);
        allCovariances_family = randn((numVisits * (numVisits - 1))/2, 1);
    
        % Diagonal and off-diagonal locations
        locsDiagonal = 1:numVisits+1:numVisits^2;
        locsOffDiag  = find(tril(ones(numVisits), -1));
    
        % Put together as a full matrix
        varCovarMatrix_family = zeros(numVisits);
        varCovarMatrix_family(locsDiagonal) = allVariances_family;
        varCovarMatrix_family(locsOffDiag)  = allCovariances_family;
    
        % Make symmetric, followed by semipositive definite
        varCovarMatrix_family = tril(varCovarMatrix_family, -1) + varCovarMatrix_family.';
        [varCovarMatrix_family, converge] = nearestSPD_timeout(varCovarMatrix_family, maxIter);
    
        if ~converge
            % warning(['Could not create SPD matrix for: ', num2str(idx), ' Repeat: ', num2str(repeats), '; ', num2str(counter), '/', num2str(nRepeats * length(gridVals))]);
            counter = counter + 1;
        else
            break;
        end
    end
    
    %% Simulate IDs
    % % Genereate IDs - let all IDs be generated at this point
    % iid_int = sort(repmat(1:nIndividuals, 1, numVisits));
    % 
    % % Generate family IDs
    % fid_int = ceil(iid_int / maxNumInFamily);
    % 
    % % Generate family and individual IDs
    % iid = cell(size(iid_int));
    % fid = cell(size(fid_int));
    % for i=1:length(iid_int)
    %     iid{i}=sprintf('I%i', iid_int(i));
    % end
    % for i=1:length(fid_int)
    %     fid{i}=sprintf('F%i', fid_int(i));
    % end

    iid_int = sort(repmat(1:nIndividuals, 1, numVisits));

    % Generate family IDs
    fid_int = ceil(iid_int / maxNumInFamily);

    % Using dec2base: zero prefixes shouldn't matter
    iid = cellstr([repmat('I', length(iid_int),1), dec2base(iid_int,10)]);
    fid = cellstr([repmat('F', length(fid_int),1), dec2base(fid_int,10)]);
    
    % Generate event IDs
    allEvents = (1:numVisits)';
    eid       = repmat(allEvents, nIndividuals, 1);
    
    %% Now, annihilate vists
    toKeep   = randperm(length(iid), nIndividuals);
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
    timepoint = eid;
    
    %% Simulate age for each ID, each event
    allIDs   = unique(iid, 'stable');
    agevec   = zeros(length(iid), 1);
    count    = 1;
    for i = 1:length(allIDs)
        whichEvents = eid(strcmpi(iid, allIDs{i}));
        howMany     = length(whichEvents);
        agevec(count:count+howMany-1) = floor(stdAges(whichEvents) .* randn(1, 1) + meanAges(whichEvents));
        count = count + howMany;
    end
    
    %% Create clusterinfo - FSE
    clusterinfo = FEMA_parse_family(iid, eid, fid, agevec, [], 'RandomEffects', {'F', 'S', 'E'});
    
    %% Create spline basis
    knots         = meanAges;
    basisFunction = createBasisFunctions(agevec, knots, 'nsk', [], 'svd');
    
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
    y_RFX   = zeros(length(iid), nyVars);
    doAgain = false;
    for fi  = 1:length(clusterinfo)
    
        % Family effect
        [~, b]   = ismember(eid(clusterinfo{fi}.jvec_fam), allEvents);
        V_family = varCovarMatrix_family(b, b);
        try
            tmp1   = sqrt(curr_var_family/curr_var_RFX) .* mvnrnd(zeros(length(clusterinfo{fi}.jvec_fam), 1), double(V_family) .* clusterinfo{fi}.V_F, nyVars)';
        catch
            [a, c] = nearestSPD_timeout(double(V_family) .* clusterinfo{fi}.V_F);
            if c
                tmp1 = sqrt(curr_var_family/curr_var_RFX) .* mvnrnd(zeros(length(clusterinfo{fi}.jvec_fam), 1), a, nyVars)';
            else
                doAgain = true;
                break
            end
        end
        % tmp1     = sqrt(curr_var_family/curr_var_RFX) .* mvnrnd(zeros(length(clusterinfo{fi}.jvec_fam), 1), double(V_family) .* clusterinfo{fi}.V_F, nyVars)';
    
        % Subject effect
        V_subj  = varCovarMatrix_subj(b, b);
        try
            tmp2   = sqrt(curr_var_subj/curr_var_RFX) .* mvnrnd(zeros(length(clusterinfo{fi}.jvec_fam), 1), double(V_subj) .* clusterinfo{fi}.V_S, nyVars)';
        catch
            [a, c] = nearestSPD_timeout(double(V_subj) .* clusterinfo{fi}.V_S);
            if c
                tmp2 = sqrt(curr_var_subj/curr_var_RFX) .* mvnrnd(zeros(length(clusterinfo{fi}.jvec_fam), 1), a, nyVars)';
            else
                doAgain = true;
                break
            end
        end
        % tmp2    = sqrt(curr_var_subj/curr_var_RFX) .* mvnrnd(zeros(length(clusterinfo{fi}.jvec_fam), 1), double(V_subj) .* clusterinfo{fi}.V_S, nyVars)';
    
        % Put them together
        y_RFX(clusterinfo{fi}.jvec_fam,:) = sqrt(curr_var_RFX) .* (tmp1 + tmp2);
    end
    
    if doAgain
        counter = counter + 1;
        continue
    end

    %% Noise
    noise   = rand(length(iid),  nyVars);
    noise   = (noise - mean(noise))./std(noise);
    noise   = noise .* sqrt(curr_var_eps)';
    
    %% Put phenotype together
    ymat = y_RFX + y_FFX + noise;
    
    %% Save everything
    toSave = ['rep', num2str(repeats, '%03d'), '-', outDir];
    
    % File_X
    save(fullfile(dirOut, outDir, [toSave, '_file_X.mat']), 'X', 'fid', 'iid', 'eid', 'agevec', 'colnames', '-v7.3');
    
    % File_ymat
    save(fullfile(dirOut, outDir, [toSave, '_file_ymat.mat']), 'ymat', 'iid', 'eid', '-v7.3');
    break
end
% File with settings
% save(fullfile(dirOut, outDir, [toSave, '_file_settings.mat']), 'curr*', 'mod*', 'V_subj', 'eff*',     ...
%                                                                'repeats', 'counter', 'basisFunction', ...
%                                                                'knots', 'varCovarMatrix*', 'allVariances*', ...
%                                                                'allCovariances*', 'V_family');

% %% Save everything
% toSave = ['rep', num2str(repeats, '%03d'), '-', outDir, '.mat'];
% save(fullfile(dirOut, outDir, toSave), 'y*', 'noise', 'curr*', 'mod*', 'eid', 'iid', 'fid', 'allEvents', 'eff*', 'repeats', 'counter', 'timepoint', 'agevec', 'X', 'X_names',       ...
%                                        'basisFunction', 'knots', 'varCovarMatrix_subj', 'allVariances_subj', 'allCovariances_subj', 'varCovarMatrix_family', 'allVariances_family', ...
%                                        'allCovariances_family');
% 
% %% Create a table for glmmTMB
% workTable = cell2table([num2cell([X, y]), iid', fid', num2cell(eid), num2cell(timepoint)], 'VariableNames', [X_names, {'y', 'IID', 'FID', 'eid', 'timepoint'}]);
% writetable(workTable, fullfile(dirOut, outDir, strrep(toSave, '.mat', '.csv')));