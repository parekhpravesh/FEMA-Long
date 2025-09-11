% Create parent ID (PID) for every individial using their mother ID (MID) 
% and father ID (FID)

%% Get data
dirData = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/data_MoBa';
load(fullfile(dirData, 'data_2025_01_21.mat'), 'dataAll');

%% Make a copy of data
dataAll_backup = dataAll;

%% Only keep some columns
dataAll = dataAll(:, 1:13);

%% Collapse into single measurement per subject
dataAll = unique(dataAll, 'rows');

%% Start by assigining MID as the PID
PID = dataAll.m_id;

%% If mother ID is empty, replace with father ID
locs      = strcmpi(PID, '');
PID(locs) = dataAll.f_id(locs);

%% Now handle situations where MID is different but FID is the same
% First subset to cases where we know who the father is
tmp_locs   = ~strcmpi(dataAll.f_id, '');
subset_FID = dataAll.f_id(tmp_locs);

% Next, quantify the number of offspring each father has
[a, b] = histcounts(categorical(subset_FID));

% Find fathers who have more than one offspring
FID_moreThanOne = b(a > 1)';

% Now, loop over each of these fathers, check who their offspring are,
% check the MID for these offspring; if they are the same, do nothing;
% else, replace PID with FID for all these children
for subjs = 1:length(FID_moreThanOne)
    % Who is this father?
    tmpFID = FID_moreThanOne{subjs};

    % What is the location?
    tmplocs = strcmpi(dataAll.f_id, tmpFID);

    % Who is/are the mother(s)?
    tmpMID = dataAll.m_id(tmplocs);

    if length(unique(tmpMID)) == 1
        continue;
    else
        PID(tmplocs) = dataAll.f_id(tmplocs);
    end
end

%% Expand PID into dataAll
[a, b]       = ismember(dataAll_backup.IID, dataAll.IID);
PID_expanded = PID(b);

%% For sanity check, retain IID
tmp_IID = dataAll_backup.IID;

%% Save
save(fullfile(dirData, 'ParentID.mat'), 'PID_expanded', 'PID', 'tmp_IID');