%% Prepare design matrix and data for longitudinal GWAS - height, weight, and BMI: FEMA
%% Add relevant folders
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/FEMA');
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/cmig_tools_utils/matlab');

%% Various paths
dirData     = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/data_MoBa';
dirGenetics = '/ess/p697/data/durable/genotype/MoBaPsychGen_v1';
filePLINK   = 'MoBaPsychGen_v1-ec-eur-batch-basic-qc';
dirOutput   = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_mainAge_skipTwin85_PID';
if ~exist(dirOutput, 'dir')
    mkdir(dirOutput);
end

%% Get data
load(fullfile(dirData, 'data_2025_01_21.mat'), 'dataAll');

%% Get parent ID
load(fullfile(dirData, 'ParentID.mat'));

%% Merge
if sum(strcmpi(dataAll.IID, tmp_IID)) ~= height(dataAll)
    error('Misaligned data');
else
    dataAll.PID = PID_expanded;
    clear PID PID_expanded tmp_IID
end

%% Get twin info
twinInfo = readtable(fullfile(dirData, 'monoList_toDelete.txt'), 'Delimiter', '');
dataAll(ismember(dataAll.IID, twinInfo.toDelete),:) = [];

%% Extract relevant variables
agevec      = dataAll.age;
sex         = double(dataAll.KJONN == 1); % Males are coded as 1 and females as 0
PCs         = dataAll{:,not(cellfun(@isempty, regexpi(dataAll.Properties.VariableNames, 'PC')))};
catgBatches = categorical(dataAll.genotyping_batch);
batchNames  = categories(catgBatches);
batches     = dummyvar(catgBatches);
batches     = batches(:,1:end-1);
intercept   = ones(height(dataAll), 1);
ymat        = [dataAll.height, dataAll.weight, dataAll.bmi];
fid         = dataAll.PID;
iid         = dataAll.IID;
eid         = dataAll.synTimePoint;
numVisits   = length(unique(eid));
colnames_y  = {'height', 'weight', 'bmi'};

%% Mean center and standardize the phenotypes
ymat = (ymat - mean(ymat))./std(ymat);

%% Covariates
X = [intercept, agevec, sex, PCs, batches];

% Ensure X is full rank
if rank(X) ~= size(X,2)
    error('X is not full rank - recheck covariates');
end

% Column names for X
colnames = [{'Intercept'; 'Age'; 'Sex'}; ...
            strrep(strcat({'bf'}, num2str((1:size(PCs,2))')), ' ', ''); ...
            batchNames(1:end-1)];

%% Save
save(fullfile(dirOutput, 'file_X.mat'), 'X', 'fid', 'iid', 'eid', 'agevec', 'colnames');
save(fullfile(dirOutput, 'file_ymat.mat'), 'ymat', 'iid', 'eid', 'colnames_y');