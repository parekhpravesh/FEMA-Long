%% PostQC procedures for MoBa: height, weight, and BMI
addpath('/ess/p697/cluster/users/parekh/software/tight_subplot');
%% Prepare to read data
% Ensure that FID is read as character
dirSource = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/data_MoBa';
optsSub   = detectImportOptions(fullfile(dirSource, 'subjects_2025_01_21.csv'));
optsSub.VariableTypes{strcmpi(optsSub.VariableNames, 'FID')} = 'char';

%% Read data
dataObs   = readtable(fullfile(dirSource, 'observations_2025_01_21.csv'));
dataSub   = readtable(fullfile(dirSource, 'subjects_2025_01_21.csv'), optsSub);

%% Inner join the data
dataAll = innerjoin(dataSub, dataObs, 'LeftKeys', 'ID', 'RightKeys', 'ID_2445');

%% List of subjects with missing age or negative age
IDs_miss_age    = dataAll.ID(isnan(dataAll.age));
IDs_neg_age     = dataAll.ID(dataAll.age < 0);

% Delete these entries
locDelete       = isnan(dataAll.age) | dataAll.age < 0;
dataAll         = dataAll(not(locDelete), :);

%% Get rid of data where height or weight is missing 
loc_missing = isnan(dataAll.height) | isnan(dataAll.weight);
dataAll(loc_missing, :) = [];

%% Ensure that dataAll is sorted by IDs followed by sorted by age
dataAll = sortrows(dataAll, {'ID', 'age'});

%% Number of unique time points
uqTimePoints = {'0w', '6w', '3m', '6m', '8m', '12m'};

% Have a mapping of actual timepoint to expected ages
expectedAges = [0, 42, 90, 180, 240, 365];

%% Find duplicate age
% Extract out age as a NaN filled in matrix with #timepoints columns
allAges = unstack(dataAll, 'age', 'timepoint', 'GroupingVariables', 'ID');

% Get rid of NaN
tmpAllAges  = cellfun(@(x) x(~isnan(x)), num2cell(allAges{:,2:end}, 2), 'UniformOutput', false);

% Find unique age per subject
tmpUqAges   = cellfun(@unique, tmpAllAges, 'UniformOutput', false);

% Length of all ages and unique ages
L1 = cellfun(@length, tmpAllAges);
L2 = cellfun(@length, tmpUqAges);
dL = L1 - L2;

% IDs where there is a duplicate age
IDs_dupAge = [allAges.ID(dL > 0), num2cell(dL(dL > 0))];

%% For these duplicate IDs, attempt to resolve duplicates
remData    = [];
unresolved = [];
mulDup     = [];
count      = 1;
for subj = 1:length(IDs_dupAge)
    % Find all rows belonging to this subject
    allLocs = find(ismember(dataAll.ID, IDs_dupAge{subj,1}));

    % Duplicated age
    temp = dataAll.age(allLocs);

    % Cannot handle more than one duplicated age here
    [a, b] = histcounts(categorical(temp));
    if length(b) < (length(temp)-1)
        mulDup{count} = IDs_dupAge{subj,1};
        warning(['Multiple duplicated age in ID: ', IDs_dupAge{subj,1}]);
        count = count + 1;
    else
        % Which rows are actually duplicated?
        wch = [];
        for l = 1:length(temp)
            if sum(temp == temp(l)) > 1
                wch = [wch; l]; %#ok<AGROW>
            end
        end
        whichRows = allLocs(wch);
    
        % Temporary subset of data excluding timepoint
        tempData = dataAll(whichRows, :);
        tempData.timepoint = [];
    
        % Are these duplicates?
        if height(unique(tempData, 'rows')) == 1
            toDelete  = whichRows(2:end);
            remData   = [remData; dataAll(toDelete, :)];
            dataAll(toDelete,:) = [];
        else
            % Cannot resolve this - delete
            unresolved = [unresolved; dataAll(whichRows,:)];
            dataAll(whichRows,:) = [];
        end
    end
end
clear whichRows allLocs tempData temp

%% Convert timepoint into visit numbers
dataAll.synTimePoint = zeros(height(dataAll),1);
for t = 1:length(uqTimePoints)
    dataAll.synTimePoint(ismember(dataAll.timepoint, uqTimePoints{t})) = t;
end

%% Is there a difference in the sort order based on age and based on timepoint
[~, ord_age] = sortrows(dataAll, {'ID', 'age'});
[~, ord_syn] = sortrows(dataAll, {'ID', 'synTimePoint'});
wchRows_ord  = find(ord_age - ord_syn);
rem_ordDiff  = dataAll(wchRows_ord,:);
dataAll(wchRows_ord, :) = [];

%% Make a list of subjects and the number of times they appear in the list
[a, b] = histcounts(categorical(dataAll.ID));

% Ensure that b is in the same order as dataAll
uqSubjs = unique(dataAll.ID, 'stable');
if sum(strcmpi(uqSubjs, b')) ~= length(uqSubjs)
    error('Something went wrong!');
end

%% Examine duplicate age
% Extract out age as a NaN filled in matrix with #timepoints columns
allAges = unstack(dataAll, 'age', 'synTimePoint', 'GroupingVariables', 'ID');

% Get rid of NaN
tmpAllAges  = cellfun(@(x) x(~isnan(x)), num2cell(allAges{:,2:end}, 2), 'UniformOutput', false);

% Find unique age per subject
tmpUqAges   = cellfun(@unique, tmpAllAges, 'UniformOutput', false);

% Length of all ages and unique ages
L1 = cellfun(@length, tmpAllAges);
L2 = cellfun(@length, tmpUqAges);
dL = L1 - L2;

% IDs where there is a duplicate age
IDs_dupAge = [allAges.ID(dL > 0), num2cell(dL(dL > 0))];

%% Check for situations where BMI does not change even though age changes
% First, discover subjects where there is at least one duplicate bmi
% Extract out height as a NaN filled in matrix with #timepoints columns
allBMI = unstack(dataAll, 'bmi', 'synTimePoint', 'GroupingVariables', 'ID');

% Get rid of NaN
tmpAllBMI = cellfun(@(x) x(~isnan(x)), num2cell(allBMI{:,2:end}, 2), 'UniformOutput', false);

% Find unique height and weight per subject
tmpUqBMI       = cellfun(@unique, tmpAllBMI, 'UniformOutput', false);

% Length of all BMIs
L111 = cellfun(@length, tmpAllBMI);
L222 = cellfun(@length, tmpUqBMI);
dLLL = L111 - L222;

% IDs where there is a duplicate height / weight / BMI
IDs_dupBMI    = allBMI.ID(dLLL > 0);

% From these IDs, eliminate subjects where age remained constant
IDs_dupBMI = setdiff(IDs_dupBMI, IDs_dupAge(:,1));

%% For the subjects where BMI is duplicated, it is a clear duplicate - delete
remData_dupBMI = [];
for subjs = 1:length(IDs_dupBMI)
    locs  = find(ismember(dataAll.ID, IDs_dupBMI{subjs}));
    tmpBMI = dataAll.bmi(locs);

    % Which rows are actually duplicated?
    wch = [];
    for l = 1:length(tmpBMI)
        if sum(tmpBMI == tmpBMI(l)) > 1
            wch = [wch; l]; %#ok<AGROW>
        end
    end
    whichRows = locs(wch);

    % Remove both as it cannot be determined which observations is correct
    remData_dupBMI = [remData_dupBMI; dataAll(whichRows,:)];
    dataAll(whichRows, :) = [];
end

%% Now put together situations where height and weight do not change even though age changes
% First, discover subjects where there is at least one duplicate height
% Extract out height as a NaN filled in matrix with #timepoints columns
allHeights = unstack(dataAll, 'height', 'synTimePoint', 'GroupingVariables', 'ID');
allWeights = unstack(dataAll, 'weight', 'synTimePoint', 'GroupingVariables', 'ID');

% Get rid of NaN
tmpAllHeights  = cellfun(@(x) x(~isnan(x)), num2cell(allHeights{:,2:end}, 2), 'UniformOutput', false);
tmpAllWeights  = cellfun(@(x) x(~isnan(x)), num2cell(allWeights{:,2:end}, 2), 'UniformOutput', false);

% Find unique height and weight per subject
tmpUqHeights   = cellfun(@unique, tmpAllHeights, 'UniformOutput', false);
tmpUqWeights   = cellfun(@unique, tmpAllWeights, 'UniformOutput', false);

% Length of all heights
L1 = cellfun(@length, tmpAllHeights);
L2 = cellfun(@length, tmpUqHeights);
dL = L1 - L2;

% Length of all weights
L11 = cellfun(@length, tmpAllWeights);
L22 = cellfun(@length, tmpUqWeights);
dLL = L11 - L22;

% IDs where there is a duplicate height / weight
IDs_dupHeight = allHeights.ID(dL  > 0);
IDs_dupWeight = allWeights.ID(dLL > 0);

% From these IDs, eliminate subjects where age remained constant
IDs_dupHeight = setdiff(IDs_dupHeight, IDs_dupAge(:,1));
IDs_dupWeight = setdiff(IDs_dupWeight, IDs_dupAge(:,1));

%% For every subject, compute age and height deltas
allAges    = unstack(dataAll, 'age',    'synTimePoint', 'GroupingVariables', 'ID');
allHeights = unstack(dataAll, 'height', 'synTimePoint', 'GroupingVariables', 'ID');

allAgeDeltas  = diff(allAges{:,2:end}, [], 2);
allLenDeltas  = diff(allHeights{:,2:end}, [], 2);
allHtAgeRatio = allLenDeltas ./ allAgeDeltas;

% Find subjects where height has decreased as time increases
IDs_decHeight  = allAges.ID(logical(sum(allLenDeltas < 0, 2)));
data_decHeight = dataAll(ismember(dataAll.ID, IDs_decHeight), :);

%% For each scenario, where height decreases, delete
remData_decHeight = [];
for subjs = 1:length(IDs_decHeight)
    locs   = find(ismember(dataAll.ID, IDs_decHeight{subjs}));
    tmpHt  = dataAll.height(locs);
    tmpAge = dataAll.age(locs);

    % Ensure age is sorted
    if not(issorted(tmpAge))
        error('Age is not sorted');
    end

    % Ensure height is not sorted
    if issorted(tmpHt)
        error('Height is already sorted; possible bug!');
    end

    % What should have been the sorted order?
    [a, b] = sort(tmpHt);

    % Which rows are not sorted?
    wchRows = locs(find((1:length(tmpHt))' - b)); %#ok<FNDSB>

    % Delete
    remData_decHeight  = [remData_decHeight; dataAll(wchRows,:)];
    dataAll(wchRows,:) = [];
end

%% Visualize parallel plots
figure;
tempData_height = unstack(dataAll, 'height', 'synTimePoint', 'GroupingVariables', 'ID');
parallelplot(tempData_height{:,2:end}, 'DataNormalization', 'none');
title('Height');

figure;
tempData_weight = unstack(dataAll, 'weight', 'synTimePoint', 'GroupingVariables', 'ID');
parallelplot(tempData_weight{:,2:end}, 'DataNormalization', 'none');
title('Weight');

figure;
tempData_bmi = unstack(dataAll, 'bmi', 'synTimePoint', 'GroupingVariables', 'ID');
parallelplot(tempData_bmi{:,2:end}, 'DataNormalization', 'none');
title('BMI');

close all

%% Save data frame
writetable(dataAll, fullfile(dirSource, 'data_2025_01_21.csv'));
save(fullfile(dirSource, 'data_2025_01_21.mat'));

% One or more of the measurement has changed
% If there are rows where both height and weight are present,
% chose that one and remove the one with missing data
% hasMissing = find(isnan(tempData.height) | isnan(tempData.weight));
% if ~isempty(hasMissing)
%     if length(hasMissing) == height(tempData)
%         % Both rows have the same amount of data; check if ages
%         % of one of the time points are better aligned with
%         % expected ages
%         tempData = dataAll(whichRows, :);
%
%         % Get expected ages
%         expAges = expectedAges(ismember(uqTimePoints, tempData.timepoint));
%
%         % Find the closest age
%         [l1,l2] = min(abs(expAges' - tempData.age));
%
%         % Resolve
%         toDelete  = whichRows(setdiff(1:length(whichRows), l2));
%         remData   = [remData; dataAll(toDelete, :)];
%         dataAll(toDelete,:) = [];
%     else
%         % Choose the one without missing
%         toDelete  = whichRows(hasMissing);
%         remData   = [remData; dataAll(toDelete, :)];
%         dataAll(toDelete,:) = [];
%     end
% else
% if isempty(hasMissing)
% end
% end

% %% What are the median, 2.5 and 97.5 percentiles of age for each timepoint
% allTimeMedians  = zeros(length(uqTimePoints),1);
% allTime250prc   = zeros(length(uqTimePoints),1);
% allTime975prc   = zeros(length(uqTimePoints),1);
% for t = 1:length(uqTimePoints)
%     allTimeMedians(t,1) = median(dataAll.age(strcmpi(dataAll.timepoint,  uqTimePoints{t})));
%     allTime250prc(t,1)  = prctile(dataAll.age(strcmpi(dataAll.timepoint, uqTimePoints{t})), 2.5);
%     allTime975prc(t,1)  = prctile(dataAll.age(strcmpi(dataAll.timepoint, uqTimePoints{t})), 97.5);
% end
% 
% % For any time point, check if the onset is less than the offset for the
% % previous time point
% for t = 2:length(uqTimePoints)
%     if(allTime250prc(t,1) <= allTime975prc(t-1,1))
%         allTime250prc(t,1) = allTime975prc(t-1,1)+1;
%     end
% end
% 
% % Summary of cut off
% tmp_summary = [uqTimePoints', num2cell([allTime250prc, allTime975prc])];

% %% What are the median, 0.5 and 99.5 percentiles of age for each timepoint
% allTimeMedians  = zeros(length(uqTimePoints),1);
% allTime050prc   = zeros(length(uqTimePoints),1);
% allTime995prc   = zeros(length(uqTimePoints),1);
% for t = 1:length(uqTimePoints)
%     allTimeMedians(t,1) = median(dataAll.age(strcmpi(dataAll.timepoint,  uqTimePoints{t})));
%     allTime050prc(t,1)  = round(prctile(dataAll.age(strcmpi(dataAll.timepoint, uqTimePoints{t})), 0.5),  0);
%     allTime995prc(t,1)  = round(prctile(dataAll.age(strcmpi(dataAll.timepoint, uqTimePoints{t})), 99.5), 0);
% end
% 
% % For any time point, check if the onset is less than the offset for the
% % previous time point
% for t = 2:length(uqTimePoints)
%     if(allTime050prc(t,1) <= allTime995prc(t-1,1))
%         allTime050prc(t,1) = allTime995prc(t-1,1)+1;
%     end
% end
% 
% % For any time point, check if the offset is greater than the onset for the
% % next time point
% for t = 1:length(uqTimePoints)-1
%     if(allTime995prc(t,1) >= allTime050prc(t+1,1))
%         allTime995prc(t,1) = allTime050prc(t+1,1)-1;
%     end
% end 
% 
% % Summary of cut off
% tmp_summary = [uqTimePoints', num2cell([allTime050prc, allTime995prc])];
% 
% %% Piece-wise histogram
% cols = [27,158,119; 217,95,2; 117,112,179; 231,41,138; 102,166,30; 230,171,2]./255;
% fig = figure('Units', 'centimeters', 'Position', [10 10 16 16]);
% hold on;
% for t = 2:length(uqTimePoints)
%     histogram(dataAll.age(strcmpi(dataAll.timepoint, uqTimePoints{t})), 'FaceColor', cols(t,:));
% end
% 
% % Plot where the histograms will be cut
% maxLim = get(gca, 'YLim');
% for t = 2:length(uqTimePoints)
%     plot([allTime050prc(t,1), allTime050prc(t,1)], maxLim, 'LineStyle', '-', 'Color', cols(t,:), 'LineWidth', 2);
%     plot([allTime995prc(t,1), allTime995prc(t,1)], maxLim, 'LineStyle', '-', 'Color', cols(t,:), 'LineWidth', 2);
% end
% close(fig);

% %% Find out which ages are not getting binned
% temp_timepoint = zeros(height(dataAll),1);
% for t = 1:length(uqTimePoints)
%     locs  = dataAll.age >= allTime050prc(t,1) & dataAll.age <= allTime995prc(t,1);
%     temp_timepoint(locs) = t;
% end
% locs = temp_timepoint == 0;
% unbinned = dataAll(locs,:);
% dataAll(locs,:) = [];

% Backup data
% backDataAll = dataAll;

% %% Handle situations where multiple visits have been assigned the same timepoint
% toWork    = groupsummary(dataAll, {'ID', 'synTimePoint'});
% toWork    = unique(toWork.ID(toWork.GroupCount > 1));
% howRes    = cell(length(toWork), 1);
% count    = 1;
% mulDup    = [];
% remData2  = [];
% 
% % For each subject, find duplicate visit; if age can be used to reasonably
% % resolve this, resolve, else delete
% for subj = 1:length(toWork)
%     % Find all rows belonging to this subject
%     allLocs = find(ismember(dataAll.ID, toWork{subj}));
% 
%     % Duplicated visit
%     temp = dataAll.synTimePoint(allLocs);
% 
%     % Cannot handle more than one duplicated visit
%     [~, b] = histcounts(categorical(temp));
%     if length(b) < (length(temp)-1)
%         mulDup{count} = toWork{subj,1};
%         count = count + 1;
%     else
%         % Which rows are actually duplicated?
%         wch = [];
%         for l = 1:length(temp)
%             if sum(temp == temp(l)) > 1
%                 wch = [wch; l]; %#ok<AGROW>
%             end
%         end
%         whichRows = allLocs(wch);
% 
%         % Now attempt to resolve this
%         expAges = expectedAges(ismember(uqTimePoints, dataAll.timepoint(whichRows)));
% 
%         % Find the closest age
%         [l1,l2] = min(abs(expAges' - dataAll.age(whichRows)));
% 
%         % Resolve
%         toDelete  = whichRows(setdiff(1:length(whichRows), l2));
%         remData2  = [remData2; dataAll(toDelete, :)];
%         dataAll(toDelete,:) = [];
%     end
% end
% clear whichRows allLocs temp
% 
% %% The last run - multiple visits need to be handled here
% remData3 = [];
% for subj = 1:length(mulDup)
%     for vis = 1:6
%         % Find all rows belonging to this subject and this visit
%         allLocs = find(ismember(dataAll.ID, mulDup{subj}) & dataAll.synTimePoint == vis);
% 
%         % If number of rows is 1, move  on
%         if length(allLocs) == 1
%             continue;
%         else
%             % Now attempt to resolve this
%             expAges = expectedAges(ismember(uqTimePoints, dataAll.timepoint(allLocs)));
% 
%             % Find the closest age
%             [l1,l2] = min(abs(expAges' - dataAll.age(allLocs)));
% 
%             % Resolve
%             toDelete  = allLocs(setdiff(1:length(allLocs), l2));
%             remData3  = [remData3; dataAll(toDelete, :)];
%             dataAll(toDelete,:) = [];
%         end
%     end
% end
% clear allLocs

% %% There are one or two sporadic datasets where the values are off
% ht_M_prctile  = zeros(length(uqTimePoints),2);
% wt_M_prctile  = zeros(length(uqTimePoints),2);
% ht_F_prctile  = zeros(length(uqTimePoints),2);
% wt_F_prctile  = zeros(length(uqTimePoints),2);
% probData_ht   = [];
% probData_wt   = [];
% 
% for tt = 1:length(uqTimePoints)
%     currLocs = dataAll.synTimePoint == tt & dataAll.KJONN == 1;
%     wchRows  = find(currLocs);
%     ht_M_prctile(tt,1) = prctile(dataAll.height(currLocs), 99.9);
%     ht_M_prctile(tt,2) = prctile(dataAll.height(currLocs),  0.1);
% 
%     wt_M_prctile(tt,1) = prctile(dataAll.weight(currLocs), 99.9);
%     wt_M_prctile(tt,2) = prctile(dataAll.weight(currLocs),  0.1);
% 
%     probData_ht = [probData_ht; wchRows(dataAll.height(currLocs) > ht_M_prctile(tt,1) | dataAll.height(currLocs) < ht_M_prctile(tt,2))];
%     probData_wt = [probData_wt; wchRows(dataAll.weight(currLocs) > wt_M_prctile(tt,1) | dataAll.weight(currLocs) < wt_M_prctile(tt,2))];
% 
%     currLocs = dataAll.synTimePoint == tt & dataAll.KJONN == 2;
%     wchRows  = find(currLocs);
%     ht_F_prctile(tt,1) = prctile(dataAll.height(currLocs), 99.9);
%     ht_F_prctile(tt,2) = prctile(dataAll.height(currLocs),  0.1);
% 
%     wt_F_prctile(tt,1) = prctile(dataAll.weight(currLocs), 99.9);
%     wt_F_prctile(tt,2) = prctile(dataAll.weight(currLocs),  0.1);
% 
%     probData_ht = [probData_ht; wchRows(dataAll.height(currLocs) > ht_F_prctile(tt,1) | dataAll.height(currLocs) < ht_F_prctile(tt,2))];
%     probData_wt = [probData_wt; wchRows(dataAll.weight(currLocs) > wt_F_prctile(tt,1) | dataAll.weight(currLocs) < wt_F_prctile(tt,2))];
% end

% close all;
% Old loop based solution below:
% Go over every subject and find either decreasing age or same age
% listDupAge = cell(1,1);
% listDecAge = cell(1,1);
% countDup   = 1;
% countDec   = 1;
% tInit      = tic;
% for subjs  = 1:length(uqSubjs)
%     locs   = strcmpi(actSubjs, uqSubjs{subjs});
%     tmpAge = sort(dataAll.age(locs));
% 
%     % Decreasing age
%     if logical(sum(diff(tmpAge) < 0))
%         listDecAge{countDec,1} = uqSubjs{subjs};
%         countDec = countDec + 1;
%     end
% 
%     % Duplicate age
%     if length(unique(tmpAge)) < length(tmpAge)
%         listDupAge{countDup,1} = uqSubjs{subjs};
%         countDup = countDup + 1;
%     end
% 
%     % Update for every 1000 subjects
%     if not(rem(subjs,1000))
%         disp(['Finished ', num2str(subjs), ' in ', num2str(toc(tInit)), 's']);
%         tInit = tic;
%     end
% end

% %% For duplicate age, check if length actually changes - for 1 duplicates
% listDupAge        = IDs_dupAge(vertcat(IDs_dupAge{:,2}) == 1, 1);
% doesChangeLength1 = false(length(listDupAge), 1);
% for subjs = 1:length(listDupAge)
% 
%     % Subset data
%     tmpData = dataAll(strcmpi(dataAll.ID_2445, listDupAge{subjs}), :);
% 
%     % Find where duplicate age occurs
%     [a, b]  = histcounts(categorical(tmpData.age));
%     whAges  = b(a > 1);
%     doesChangeLength1(subjs,1) = length(unique(tmpData.length(tmpData.age == str2double(whAges)))) > 1;
% end
% IDs_dupAge_lengthChanges1   = listDupAge(doesChangeLength1);
% IDs_dupAge_lengthNoChanges1 = listDupAge(not(doesChangeLength1));
% 
% %% Repeat for 2 duplicates
% listDupAge        = IDs_dupAge(vertcat(IDs_dupAge{:,2}) == 2, 1);
% doesChangeLength2 = false(length(listDupAge), 2);
% for subjs = 1:length(listDupAge)
% 
%     % Subset data
%     tmpData = dataAll(strcmpi(dataAll.ID_2445, listDupAge{subjs}), :);
% 
%     % Find where duplicate age occurs
%     [a, b]  = histcounts(categorical(tmpData.age));
%     whAges  = b(a > 1);
%     tmpChan = zeros(length(whAges),1);
%     for whc = 1:length(whAges) % Loop isn't necessary
%         doesChangeLength2(subjs,whc) = length(unique(tmpData.length(tmpData.age == str2double(whAges(whc))))) > 1;
%     end
%     % if tmpChan(1) > 1
%     %     doesChangeLength2(subjs,1) = true;
%     % end
%     % if tmpChan(2) > 1
%     %     doesChangeLength2(subjs,2) = true;
%     % end    
% end
% 
% IDs_dupAge_lengthChanges2   = listDupAge(doesChangeLength2(:,1) | doesChangeLength2(:,2));
% IDs_dupAge_lengthNoChanges2 = listDupAge(not(doesChangeLength2(:,1) | doesChangeLength2(:,2)));

% %% Stack ID, problematic height, and corresponding age next to each other
% forVis_dupLength = cell(length(IDs_dupHeight), 5);
% counter = 1;
% for ids = 1:length(IDs_dupHeight)
% 
%     % Subset data
%     tmpData = dataAll(ismember(dataAll.ID_2445, IDs_dupHeight{ids}), :);
% 
%     % Find locations where height is the same
%     [a, b] = histcounts(categorical(tmpData.length));
% 
%     % Problematic height(s)
%     probHts = b(a > 1);
% 
%     % For this subject, record the number of problematic heights
%     forVis_dupLength{counter, 1} = IDs_dupHeight{ids};
%     forVis_dupLength{counter, 2} = length(probHts);
% 
%     % Go over each problematic height and record age/height
%     for ht = 1:length(probHts)
%         ll = tmpData.length == str2double(probHts{ht});
%         forVis_dupLength{counter, 3} = tmpData.age(ll);
%         forVis_dupLength{counter, 4} = tmpData.length(ll);
%         forVis_dupLength{counter, 5} = diff(tmpData.age(ll));
%         counter = counter + 1;
%     end
% end
% histogram(vertcat(forVis_dupLength{:,5}), 0:20:1000);

% %% Potentially problematic ratios
% IDs_ProbRatio   = allAges.ID_2445(logical(sum(abs(allHtAgeRatio) > 0.25, 2)));
% uqIDs_ProbRatio = setdiff(IDs_ProbRatio, [IDs_dupAge(:,1); IDs_dupHeight; IDs_decHeight]);
% ProbRatio       = dataAll(ismember(dataAll.ID_2445, IDs_ProbRatio),   :);
% ProbRatio2      = dataAll(ismember(dataAll.ID_2445, uqIDs_ProbRatio), :);

% % Old loop based solution below
% ageDelta    = zeros(length(uqSubjs), length(uqTimePoints)-1);
% heightDelta = zeros(length(uqSubjs), length(uqTimePoints)-1);
% 
% tInit     = tic;
% for subjs = 1:length(uqSubjs)
%     tmpData = dataAll(strcmpi(dataAll.ID_2445, uqSubjs{subjs}), :);
%     tmpData = sortrows(tmpData, 'SynTimepoint');
%     tmpPts  = height(tmpData)-1;
% 
%     % Calculate deltas
%     ageDelta(subjs, 1:tmpPts)    = diff(tmpData.age);
%     heightDelta(subjs, 1:tmpPts) = diff(tmpData.length);
% 
%     % Update for every 1000 subjects
%     if not(rem(subjs,1000))
%         disp(['Finished ', num2str(subjs), ' in ', num2str(toc(tInit)), 's']);
%         tInit = tic;
%     end
% end
% 
% % Calculate ratio
% ratio = heightDelta./ageDelta;
% 
% % Potentially problematic subjects
% tmpPotProb = dataAll(ismember(dataAll.ID_2445, uqSubjs(logical(sum(abs(ratio) > 0.35 & not(isinf(ratio)), 2)))), :);

% %% Compile data for every "time point"
% [a, b] = histcounts(categorical(dataAll.ID_2445));
% 
% [tmpLength_1, tmpWeight_1, tmpBMI_1, ...
%  allDiff_1,   allData_1,   isOut_1]  = returnData(dataAll, 1, a, b);
% 
% [tmpLength_2, tmpWeight_2, tmpBMI_2, ...
%  allDiff_2,   allData_2,   isOut_2]  = returnData(dataAll, 2, a, b);
% 
% [tmpLength_3, tmpWeight_3, tmpBMI_3, ...
%  allDiff_3,   allData_3,   isOut_3]  = returnData(dataAll, 3, a, b);
% 
% [tmpLength_4, tmpWeight_4, tmpBMI_4, ...
%  allDiff_4,   allData_4,   isOut_4]  = returnData(dataAll, 4, a, b);
% 
% [tmpLength_5, tmpWeight_5, tmpBMI_5, ...
%  allDiff_5,   allData_5,   isOut_5]  = returnData(dataAll, 5, a, b);
% 
% [tmpLength_6, tmpWeight_6, tmpBMI_6, ...
%  allDiff_6,   allData_6,   isOut_6]  = returnData(dataAll, 6, a, b);
% 
% [tmpLength_7, tmpWeight_7, tmpBMI_7, ...
%  allDiff_7,   allData_7,   isOut_7]  = returnData(dataAll, 7, a, b);
% 
% [tmpLength_8, tmpWeight_8, tmpBMI_8, ...
%  allDiff_8,   allData_8,   isOut_8]  = returnData(dataAll, 8, a, b);
% 
% [tmpLength_9, tmpWeight_9, tmpBMI_9, ...
%  allDiff_9,   allData_9,   isOut_9]  = returnData(dataAll, 9, a, b);
% 
% [tmpLength_10, tmpWeight_10, tmpBMI_10, ...
%  allDiff_10,   allData_10,   isOut_10]  = returnData(dataAll, 10, a, b);
% 
% [tmpLength_11, tmpWeight_11, tmpBMI_11, ...
%  allDiff_11,   allData_11,   isOut_11]  = returnData(dataAll, 11, a, b);

% %% How do the parallel plots for length look?
% fig  = figure('Units', 'centimeters', 'Position', [10 10 16 16]);
% allT = tiledlayout(5, 2);
% 
% % Two time points
% nexttile;
% parallelplot(tmpLength_2, 'DataNormalization', 'none');
% 
% % Three time points
% nexttile;
% parallelplot(tmpLength_3, 'DataNormalization', 'none');
% 
% % Four time points
% nexttile;
% parallelplot(tmpLength_4, 'DataNormalization', 'none');
% 
% % Five time points
% nexttile;
% parallelplot(tmpLength_5, 'DataNormalization', 'none');
% 
% % Six time points
% nexttile;
% parallelplot(tmpLength_6, 'DataNormalization', 'none');
% 
% % Seven time points
% nexttile;
% parallelplot(tmpLength_7, 'DataNormalization', 'none');
% 
% % Eight time points
% nexttile;
% parallelplot(tmpLength_8, 'DataNormalization', 'none');
% 
% % Nine time points
% nexttile;
% parallelplot(tmpLength_9, 'DataNormalization', 'none');
% 
% % Ten time points
% nexttile;
% parallelplot(tmpLength_10, 'DataNormalization', 'none');
% 
% % Eleven time points
% nexttile;
% parallelplot(tmpLength_11, 'DataNormalization', 'none');
% 
% %% How do the parallel plots for weight look?
% fig  = figure('Units', 'centimeters', 'Position', [10 10 16 16]);
% allT = tiledlayout(5, 2);
% 
% % Two time points
% nexttile;
% parallelplot(tmpWeight_2, 'DataNormalization', 'none');
% 
% % Three time points
% nexttile;
% parallelplot(tmpWeight_3, 'DataNormalization', 'none');
% 
% % Four time points
% nexttile;
% parallelplot(tmpWeight_4, 'DataNormalization', 'none');
% 
% % Five time points
% nexttile;
% parallelplot(tmpWeight_5, 'DataNormalization', 'none');
% 
% % Six time points
% nexttile;
% parallelplot(tmpWeight_6, 'DataNormalization', 'none');
% 
% % Seven time points
% nexttile;
% parallelplot(tmpWeight_7, 'DataNormalization', 'none');
% 
% % Eight time points
% nexttile;
% parallelplot(tmpWeight_8, 'DataNormalization', 'none');
% 
% % Nine time points
% nexttile;
% parallelplot(tmpWeight_9, 'DataNormalization', 'none');
% 
% % Ten time points
% nexttile;
% parallelplot(tmpWeight_10, 'DataNormalization', 'none');
% 
% % Eleven time points
% nexttile;
% parallelplot(tmpWeight_11, 'DataNormalization', 'none');
% 
% %% How do parallel plots for BMI look?
% fig  = figure('Units', 'centimeters', 'Position', [10 10 16 16]);
% allT = tiledlayout(5, 2);
% 
% % Two time points
% nexttile;
% parallelplot(tmpBMI_2, 'DataNormalization', 'none');
% 
% % Three time points
% nexttile;
% parallelplot(tmpBMI_3, 'DataNormalization', 'none');
% 
% % Four time points
% nexttile;
% parallelplot(tmpBMI_4, 'DataNormalization', 'none');
% 
% % Five time points
% nexttile;
% parallelplot(tmpBMI_5, 'DataNormalization', 'none');
% 
% % Six time points
% nexttile;
% parallelplot(tmpBMI_6, 'DataNormalization', 'none');
% 
% % Seven time points
% nexttile;
% parallelplot(tmpBMI_7, 'DataNormalization', 'none');
% 
% % Eight time points
% nexttile;
% parallelplot(tmpBMI_8, 'DataNormalization', 'none');
% 
% % Nine time points
% nexttile;
% parallelplot(tmpBMI_9, 'DataNormalization', 'none');
% 
% % Ten time points
% nexttile;
% parallelplot(tmpBMI_10, 'DataNormalization', 'none');
% 
% % Eleven time points
% nexttile;
% parallelplot(tmpBMI_11, 'DataNormalization', 'none');

% %% All subjects with negative height
% isOut_All = [isOut_2; isOut_3; isOut_4; isOut_5;  isOut_6; ...
%              isOut_7; isOut_8; isOut_9; isOut_10; isOut_11];


% function [outDataLength, outDataWeight, outDataBMI, ...
%           allDiff, dataAll, isOut] = returnData(dataAll, toSample, IDcounts, IDcatgList)
% % Find locations
% toLen   = IDcatgList(IDcounts == toSample);
% locs    = ismember(dataAll.ID_2445, toLen);
% 
% % Subset data
% dataAll = dataAll(locs,:);
% 
% % Rearrange
% outDataLength   = zeros(length(toLen), toSample);
% outDataWeight   = zeros(length(toLen), toSample);
% outDataBMI      = zeros(length(toLen), toSample);
% for tim = 1:toSample
%     loc = dataAll.SynTimepoint == tim;
%     outDataLength(:,tim) = dataAll.length(loc);
%     outDataWeight(:,tim) = dataAll.weight(loc);
%     outDataBMI(:,tim)    = dataAll.bmi(loc);
% end
% allDiff = diff(outDataLength, [], 2);
% 
% % Return subjects with negative diff
% isOut = toLen(logical(sum(allDiff < 0, 2)))';
% end