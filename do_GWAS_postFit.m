%% Post-fit follow-up
%% Generate summary statistics for compiled version: sAge
dirOutput = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_sAge_skipTwin85_PID/results_FEMA_compiled';
GWAS_outPrefix = 'FEMA-Long-sAge_Chunk-0';
FEMA_gatherGWAS(dirOutput, GWAS_outPrefix, false, dirOutput, ['SummaryStatistics-', GWAS_outPrefix]);

%% Generate summary statistics for compiled version: mainAge
dirOutput = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_mainAge_skipTwin85_PID/results_FEMA_compiled';
GWAS_outPrefix = 'FEMA-Long-mainAge_Chunk-0';
FEMA_gatherGWAS(dirOutput, GWAS_outPrefix, false, dirOutput, ['SummaryStatistics-', GWAS_outPrefix]);

%% Compute weighted sum of spline functions: sAge - actual
load('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_sAge_skipTwin85_PID/file_basisFunctions.mat', 'basisSubset', 'Xvars');
load('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_sAge_skipTwin85_PID/results_FEMA_actual/SummaryStatistics-FEMA-Long-sAge_Chunk-.mat', 'beta_hat', 'coeffCovar');
[beta_bf_ht,  SE_bf_ht,  Z_bf_ht,  beta_dbf_ht,  SE_dbf_ht,  Z_dbf_ht]  = FEMA_convert_splines(basisSubset, Xvars, squeeze(beta_hat(:,:,1))', permute(squeeze(coeffCovar(:,:,:,1)), [2, 3, 1]), 2:7, 1);
[beta_bf_wt,  SE_bf_wt,  Z_bf_wt,  beta_dbf_wt,  SE_dbf_wt,  Z_dbf_wt]  = FEMA_convert_splines(basisSubset, Xvars, squeeze(beta_hat(:,:,2))', permute(squeeze(coeffCovar(:,:,:,2)), [2, 3, 1]), 2:7, 1);
[beta_bf_bmi, SE_bf_bmi, Z_bf_bmi, beta_dbf_bmi, SE_dbf_bmi, Z_dbf_bmi] = FEMA_convert_splines(basisSubset, Xvars, squeeze(beta_hat(:,:,3))', permute(squeeze(coeffCovar(:,:,:,3)), [2, 3, 1]), 2:7, 1);

clear beta_hat coeffCovar

% Cast everything as single precision
beta_bf_ht  = single(beta_bf_ht);
SE_bf_ht    = single(SE_bf_ht);
Z_bf_ht     = single(Z_bf_ht);
beta_dbf_ht = single(beta_dbf_ht);
SE_dbf_ht   = single(SE_dbf_ht);
Z_dbf_ht    = single(Z_dbf_ht);

beta_bf_wt  = single(beta_bf_wt);
SE_bf_wt    = single(SE_bf_wt);
Z_bf_wt     = single(Z_bf_wt);
beta_dbf_wt = single(beta_dbf_wt);
SE_dbf_wt   = single(SE_dbf_wt);
Z_dbf_wt    = single(Z_dbf_wt);

beta_bf_bmi  = single(beta_bf_bmi);
SE_bf_bmi    = single(SE_bf_bmi);
Z_bf_bmi     = single(Z_bf_bmi);
beta_dbf_bmi = single(beta_dbf_bmi);
SE_dbf_bmi   = single(SE_dbf_bmi);
Z_dbf_bmi    = single(Z_dbf_bmi);

save('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_sAge_skipTwin85_PID/results_FEMA_actual/splineFits_bf.mat', 'beta_bf*', 'SE_bf*', 'Z_bf*', '-v7.3');
save('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_sAge_skipTwin85_PID/results_FEMA_actual/splineFits_dbf.mat', 'beta_dbf*', 'SE_dbf*', 'Z_dbf*', '-v7.3');

clear beta* SE* Z*

load('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_sAge_skipTwin85_PID/results_FEMA_compiled/SummaryStatistics-FEMA-Long-sAge_Chunk-0.mat', 'beta_hat', 'coeffCovar');
[beta_bf_ht,  SE_bf_ht,  Z_bf_ht,  beta_dbf_ht,  SE_dbf_ht,  Z_dbf_ht]  = FEMA_convert_splines(basisSubset, Xvars, squeeze(beta_hat(:,:,1))', permute(squeeze(coeffCovar(:,:,:,1)), [2, 3, 1]), 2:7, 1);
[beta_bf_wt,  SE_bf_wt,  Z_bf_wt,  beta_dbf_wt,  SE_dbf_wt,  Z_dbf_wt]  = FEMA_convert_splines(basisSubset, Xvars, squeeze(beta_hat(:,:,2))', permute(squeeze(coeffCovar(:,:,:,2)), [2, 3, 1]), 2:7, 1);
[beta_bf_bmi, SE_bf_bmi, Z_bf_bmi, beta_dbf_bmi, SE_dbf_bmi, Z_dbf_bmi] = FEMA_convert_splines(basisSubset, Xvars, squeeze(beta_hat(:,:,3))', permute(squeeze(coeffCovar(:,:,:,3)), [2, 3, 1]), 2:7, 1);

clear beta_hat coeffCovar

% Cast everything as single precision
beta_bf_ht  = single(beta_bf_ht);
SE_bf_ht    = single(SE_bf_ht);
Z_bf_ht     = single(Z_bf_ht);
beta_dbf_ht = single(beta_dbf_ht);
SE_dbf_ht   = single(SE_dbf_ht);
Z_dbf_ht    = single(Z_dbf_ht);

beta_bf_wt  = single(beta_bf_wt);
SE_bf_wt    = single(SE_bf_wt);
Z_bf_wt     = single(Z_bf_wt);
beta_dbf_wt = single(beta_dbf_wt);
SE_dbf_wt   = single(SE_dbf_wt);
Z_dbf_wt    = single(Z_dbf_wt);

beta_bf_bmi  = single(beta_bf_bmi);
SE_bf_bmi    = single(SE_bf_bmi);
Z_bf_bmi     = single(Z_bf_bmi);
beta_dbf_bmi = single(beta_dbf_bmi);
SE_dbf_bmi   = single(SE_dbf_bmi);
Z_dbf_bmi    = single(Z_dbf_bmi);

save('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_sAge_skipTwin85_PID/results_FEMA_compiled/splineFits_bf.mat', 'beta_bf*', 'SE_bf*', 'Z_bf*', '-v7.3');
save('/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_sAge_skipTwin85_PID/results_FEMA_compiled/splineFits_dbf.mat', 'beta_dbf*', 'SE_dbf*', 'Z_dbf*', '-v7.3');
