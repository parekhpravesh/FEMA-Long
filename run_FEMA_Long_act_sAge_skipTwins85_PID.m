%% Longitudinal GWAS - height, weight, and BMI: FEMA
%% Add relevant folders
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/FEMA');
addpath('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/cmig_tools_internal/cmig_tools_utils/matlab');

%% Various paths
dirData     = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_sAge_skipTwin85_PID';
dirGRM      = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/data_MoBa';
dirGenetics = '/ess/p697/data/durable/genotype/MoBaPsychGen_v1';
filePLINK   = 'MoBaPsychGen_v1-ec-eur-batch-basic-qc';
dirOutput   = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_sAge_skipTwin85_PID/results_FEMA_actual';
if ~exist(dirOutput, 'dir')
    mkdir(dirOutput);
end

%% Load variables
load(fullfile(dirData, 'file_X.mat'), 'X', 'iid', 'eid', 'fid', 'agevec');
load(fullfile(dirData, 'file_ymat.mat'), 'ymat');
load(fullfile(dirData, 'file_basisFunctions.mat'), 'basisFunction');

%% Get pihatmat
grmInfo = load(fullfile(dirGRM, 'GRMData_FEMA.mat'));

% Read binary file
f   = fopen(fullfile(dirGRM, 'GRMData_FEMA.dat'), 'r');
GRM = fread(f, [length(grmInfo.uqObservations) length(grmInfo.uqObservations)], 'double');
fclose(f);

% Make pihatmat full matrix
GRM = GRM + GRM.';

% Make diagonal equal to 1
tmp = size(GRM,1);
GRM(1:1+tmp:tmp*tmp) = 1;

% Convert to single
GRM = single(GRM);

%% Does GRM need re-ordering?
[a, b, c] = unique(iid, 'stable');
if length(a) ~= length(grmInfo.uqObservations)
    reorderGRM = true;
else
    if sum(strcmpi(grmInfo.uqObservations, a)) ~= length(a)
        reorderGRM = true;
    else
        reorderGRM = false;
    end
end

% Perform reordering, if required
if reorderGRM
    [~, wch] = ismember(a, grmInfo.uqObservations);
    GRM = GRM(wch, wch);
end

%% FEMA settings
RandomEffects   = {'F', 'A', 'S', 'E'};
returnReusable  = true;
contrasts       = [];
nbins           = 0;
niter           = 1;
CovType         = 'unstructured';
chunkSize       = 5000;
splitBy         = 'snp';
SingleOrDouble  = 'double';
numWorkers      = 18;
numThreads      = 7;
GWAS_outPrefix  = 'FEMA-Long-sAge_Chunk-';

%% FEMA
[beta_hat,      beta_se,        zmat,        logpmat,                     ...
 sig2tvec,      sig2mat,        Hessmat,     logLikvec,                   ...
 beta_hat_perm, beta_se_perm,   zmat_perm,   sig2tvec_perm,               ...
 sig2mat_perm,  logLikvec_perm, binvec_save, nvec_bins,                   ...
 tvec_bins,     FamilyStruct,   coeffCovar,  reusableVars] =              ...
 FEMA_fit(X, iid, eid, fid, agevec, ymat, niter, contrasts, nbins,        ...
          GRM, 'RandomEffects', RandomEffects, 'CovType', 'unstructured', ...
          'returnReusable', returnReusable, 'SingleOrDouble', SingleOrDouble);

%% Save intermediate results
toSave = {'beta_hat', 'beta_se', 'zmat', 'logpmat', 'sig2tvec',  'sig2mat', ...
          'coeffCovar', 'binvec_save', 'nvec_bins', 'tvec_bins', 'reusableVars'};
tmpInfo = whos;
if sum([tmpInfo(ismember({tmpInfo(:).name}', toSave)).bytes]) > 2^31
    save(fullfile(dirOutput, 'FEMA_fit_estimates.mat'), 'beta_hat', 'beta_se',  ...
        'zmat', 'logpmat', 'sig2tvec',  'sig2mat', 'coeffCovar', 'binvec_save', ...
        'nvec_bins', 'tvec_bins', 'reusableVars', '-v7.3');
else
    save(fullfile(dirOutput, 'FEMA_fit_estimates.mat'), 'beta_hat', 'beta_se',  ...
        'zmat', 'logpmat', 'sig2tvec',  'sig2mat', 'coeffCovar', 'binvec_save', ...
        'nvec_bins', 'tvec_bins', 'reusableVars');
end

%% Start GWAS timer
tinit = tic;

%% Get some info about genetics
[~, Chr, SNPID, BP, check, errMsg, genInfo] = ...
 FEMA_parse_PLINK(fullfile(dirGenetics, filePLINK), iid, [], true);
if ~check
    error(errMsg);
end

%% Compile some variables
[allWsTerms, tCompile] = FEMA_compileTerms(FamilyStruct.clusterinfo, binvec_save,            ...
                                           sig2mat, RandomEffects, FamilyStruct.famtypevec,  ...
                                           reusableVars.GroupByFamType, CovType, SingleOrDouble, reusableVars.visitnum);

%% Divide data into chunks
[splitInfo, tDivide] = divideSNPs(fullfile(dirGenetics, filePLINK), splitBy, ...
                                 chunkSize, GWAS_outPrefix, SNPID, Chr, BP, genInfo);

%% Clear up some memory
clear GRM dataAll genInfo

%% Initialize parallel cluster
startPool        = tic;
local            = parcluster('local');
local.NumThreads = numThreads;
pool             = local.parpool(numWorkers); % 'IdleTimeout', 240
tPoolCreate      = toc(startPool);

%% Run FEMA GWAS
ymat_res_gls = reusableVars.ymat_res_gls;
parfor parts = 1:length(splitInfo)
    t1 = tic;
    FEMA_fit_GWAS(splitInfo{parts}, ymat_res_gls, binvec_save, X, allWsTerms, ...
                 'bfSNP', basisFunction, 'outDir', dirOutput,                 ...
                 'outName', splitInfo{parts}.outName, 'doCoeffCovar', true,   ...
                 'SingleOrDouble', SingleOrDouble);
    disp(['Finished: ', num2str(parts, '%04d'), ' in ', num2str(toc(t1), '%.2f'), 's']);
end

%% End timer
tGWAS = toc(tinit);

%% Delete pool
deletePool = tic;
delete(pool);
tPoolDelete = toc(deletePool);

%% Clear up some memory
clear local splitInfo Chr SNPID BP ymat_res_gls

%% Also generate summary statistics
startGather = tic;
FEMA_gatherGWAS(dirOutput, GWAS_outPrefix, false, dirOutput, ['SummaryStatistics-', GWAS_outPrefix]);
tGather = toc(startGather);

%% Save some additional timing information
save(fullfile(dirOutput, 'additionalVars.mat'), 'tGWAS', 'tCompile', 'tDivide', ...
                                                'tPoolCreate', 'tPoolDelete', 'tGather');