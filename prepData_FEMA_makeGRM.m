%% Prepare GRM
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/cmig_tools_utils/matlab');
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/FEMA');

dirGenetics = '/ess/p697/data/durable/genotype/MoBaPsychGen_v1';
dirOutput   = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/data_MoBa';
filePLINK   = 'MoBaPsychGen_v1-ec-eur-batch-basic-qc';
fileSNPs    = '500k_N_genotyped_1+_info_0.97785.snps';

% Read in the list of SNPs
fid  = fopen(fullfile(dirGenetics, fileSNPs), 'r');
snps = textscan(fid, '%s');
fclose(fid);
snps = snps{1};

% Prepare list of unique subjects
dirSubjects             = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/data_MoBa';
load(fullfile(dirSubjects, 'data_2025_01_21.mat'), 'dataAll');
[uqObservations, ~, c]  = unique(dataAll.IID,  'stable');

%% Get list of SNPs to work with
[~, Chr, SNPID, basePair, check, errMsg, benchmark] =  FEMA_parse_PLINK(fullfile(dirGenetics, filePLINK), uqObservations, [], true);
[a, b]   = ismember(snps, SNPID);
toSample = SNPID(sort(b));

%% Read standardized full genetic data for calculating pihatmat
genomat   = FEMA_parse_PLINK(fullfile(dirGenetics, filePLINK), uqObservations, ...
                              toSample, false, false, true, true, 'std', 'emperical');

%% Compute pihatmat
pihatmat = corrcoef(genomat');

%% Lower triangle, followed by double
pihatmat = double(tril(pihatmat));

%% Save as binary file
fid = fopen(fullfile(dirOutput, 'GRMData_FEMA.dat'), 'w');
fwrite(fid, pihatmat, 'double');
fclose(fid);

%% Save everything
save(fullfile(dirOutput, 'GRMData_FEMA.mat'), 'uqObservations', 'c', '-v7.3');