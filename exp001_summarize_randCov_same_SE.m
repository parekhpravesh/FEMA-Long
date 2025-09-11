addpath('/ess/p697/cluster/users/parekh/software/tight_subplot');
dirWork = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/exp001_randCov_same_SE';
saveLoc = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/summary';

if not(exist(saveLoc, 'dir'))
    mkdir(saveLoc);
end

listExp     = dir(fullfile(dirWork, '0*'));
allResults  = cell(length(listExp), 50);
numVisits   = 5;
locOffDiag  = find(tril(ones(numVisits),-1));
locWithDiag = find(tril(ones(numVisits)));

% Warning codes
warnCodes = {'Non-positive definite Hessian matrix'; 'Iteration limit reached'; 'False convergence'};
warnAssoc = [1, 2, 3];

%% Actual compilation
for idx = 1:length(listExp)
    listReps = dir(fullfile(dirWork, listExp(idx).name, 'rep*_file_X.mat'));
    for reps = 1:length(listReps)
        basename = strrep(listReps(reps).name, '_file_X', '');
        res_FEMA_act  = load(fullfile(dirWork, listExp(idx).name, ['FEMA_actual-', basename]));
        res_FEMA_com  = load(fullfile(dirWork, listExp(idx).name, ['FEMA_compiled-', strrep(basename, '.mat', '_estimates.mat')]));
        trueVals      = load(fullfile(dirWork, listExp(idx).name, strrep(basename, '.mat', '_file_settings.mat')), 'mod_FFX', 'varCovarMatrix', 'curr_var_*');
        coeff_glmm    = readtable(fullfile(dirWork,  listExp(idx).name, ['glmmTMB_coefficients-', strrep(basename, '.mat', '.csv')]));
        varCovar_glmm = readmatrix(fullfile(dirWork, listExp(idx).name, ['glmmTMB_varCovar-', strrep(basename, '.mat', '.csv')]));

        % Scaling the trueVals
        trueVals.varCovarMatrix = (trueVals.varCovarMatrix .* trueVals.curr_var_subj) + eye(5) .* trueVals.curr_var_eps;
        
        try
            warnMsg = fileread(fullfile(dirWork, listExp(idx).name, ['glmmTMB_varCovar-warning-', strrep(basename, '.mat', '.txt')]));
            if contains(warnMsg, 'false convergence')
                temp = 3;
            else
                if contains(warnMsg, 'non-positive')
                    temp = 1;
                else
                    if contains(warnMsg, 'iteration limit')
                        temp = 2;
                    else
                        temp = 0;
                    end
                end
            end
        catch
            warnMsg = '';
            temp = 0;
        end
        res_FEMA_act.sig2use                     = res_FEMA_act.sig2mat .* res_FEMA_act.sig2tvec;
        res_FEMA_com.sig2use                     = res_FEMA_com.sig2mat .* res_FEMA_com.sig2tvec;
        allResults{idx,reps}.res_FEMA_act        = res_FEMA_act;
        allResults{idx,reps}.res_FEMA_com        = res_FEMA_com;
        allResults{idx,reps}.res_glmm_coeff      = coeff_glmm;
        allResults{idx,reps}.res_glmm_varCovar   = varCovar_glmm;
        allResults{idx,reps}.ExpName             = listExp(idx).name;
        allResults{idx,reps}.RepName             = listReps(reps).name;

        % Calculate sum of squared differences: glmm - FEMA actual
        allResults{idx,reps}.SSE_glmm_FEMAact_beta  = sum((coeff_glmm.Estimate - res_FEMA_act.beta_hat).^2);
        allResults{idx,reps}.SSE_glmm_FEMAact_SE    = sum((coeff_glmm.Std_Error - res_FEMA_act.beta_se).^2);
        allResults{idx,reps}.SSE_glmm_FEMAact_zmat  = sum((coeff_glmm.zValue   - res_FEMA_act.zmat).^2);
        allResults{idx,reps}.SSE_glmm_FEMAact_var   = sum((diag(varCovar_glmm) - diag(res_FEMA_act.sig2use)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAact_covar = sum((varCovar_glmm(locOffDiag) - res_FEMA_act.sig2use(locOffDiag)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAact_sig2  = sum((varCovar_glmm(locWithDiag) - res_FEMA_act.sig2use(locWithDiag)).^2);

        % Calculate sum of squared differences: glmm - FEMA compiled
        allResults{idx,reps}.SSE_glmm_FEMAcom_beta  = sum((coeff_glmm.Estimate - res_FEMA_com.beta_hat).^2);
        allResults{idx,reps}.SSE_glmm_FEMAcom_SE    = sum((coeff_glmm.Std_Error - res_FEMA_com.beta_se).^2);
        allResults{idx,reps}.SSE_glmm_FEMAcom_zmat  = sum((coeff_glmm.zValue   - res_FEMA_com.zmat).^2);
        allResults{idx,reps}.SSE_glmm_FEMAcom_var   = sum((diag(varCovar_glmm) - diag(res_FEMA_com.sig2use)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAcom_covar = sum((varCovar_glmm(locOffDiag) - res_FEMA_com.sig2use(locOffDiag)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAcom_sig2  = sum((varCovar_glmm(locWithDiag) - res_FEMA_com.sig2use(locWithDiag)).^2);

        % Calculate sum of squared differences: FEMA actual - FEMA compiled
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_beta  = sum((res_FEMA_act.beta_hat - res_FEMA_com.beta_hat).^2);
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_SE    = sum((res_FEMA_act.beta_se - res_FEMA_com.beta_se).^2);
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_zmat  = sum((res_FEMA_act.zmat   - res_FEMA_com.zmat).^2);
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_var   = sum((diag(res_FEMA_act.sig2use) - diag(res_FEMA_com.sig2use)).^2);
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_covar = sum((res_FEMA_act.sig2use(locOffDiag) - res_FEMA_com.sig2use(locOffDiag)).^2);
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_sig2  = sum((res_FEMA_act.sig2use(locWithDiag) - res_FEMA_com.sig2use(locWithDiag)).^2);

        % Calculate sum of squared differences: true - FEMA actual
        allResults{idx,reps}.SSE_true_FEMAact_beta  = sum((trueVals.mod_FFX - res_FEMA_act.beta_hat).^2);
        allResults{idx,reps}.SSE_true_FEMAact_sig2  = sum((trueVals.varCovarMatrix(locWithDiag) - res_FEMA_act.sig2use(locWithDiag)).^2);

        % Calculate sum of squared differences: true - glmmTMB
        allResults{idx,reps}.SSE_true_glmm_beta  = sum((trueVals.mod_FFX - coeff_glmm.Estimate).^2);
        allResults{idx,reps}.SSE_true_glmm_sig2  = sum((trueVals.varCovarMatrix(locWithDiag) - varCovar_glmm(locWithDiag)).^2);

        % Calculate sum of squared differences: true - FEMA compiled
        allResults{idx,reps}.SSE_true_FEMAcom_beta  = sum((trueVals.mod_FFX - res_FEMA_com.beta_hat).^2);
        allResults{idx,reps}.SSE_true_FEMAcom_sig2  = sum((trueVals.varCovarMatrix(locWithDiag) - res_FEMA_com.sig2use(locWithDiag)).^2);
        

        % Calculate root mean squared error - this is the mean over the
        % fixed effects; could additionally be meaned over repeats to get
        % the mean and standard deviation of RMSE
        % RMSE: glmm - FEMA actual
        allResults{idx,reps}.RMSE_glmm_FEMAact_beta  = sqrt(mean((coeff_glmm.Estimate - res_FEMA_act.beta_hat).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAact_SE    = sqrt(mean((coeff_glmm.Std_Error - res_FEMA_act.beta_se).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAact_zmat  = sqrt(mean((coeff_glmm.zValue   - res_FEMA_act.zmat).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAact_var   = sqrt(mean((diag(varCovar_glmm) - diag(res_FEMA_act.sig2use)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAact_covar = sqrt(mean((varCovar_glmm(locOffDiag) - res_FEMA_act.sig2use(locOffDiag)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAact_sig2  = sqrt(mean((varCovar_glmm(locWithDiag) - res_FEMA_act.sig2use(locWithDiag)).^2));

        % RMSE: glmm - FEMA compiled
        allResults{idx,reps}.RMSE_glmm_FEMAcom_beta  = sqrt(mean((coeff_glmm.Estimate - res_FEMA_com.beta_hat).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAcom_SE    = sqrt(mean((coeff_glmm.Std_Error - res_FEMA_com.beta_se).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAcom_zmat  = sqrt(mean((coeff_glmm.zValue   - res_FEMA_com.zmat).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAcom_var   = sqrt(mean((diag(varCovar_glmm) - diag(res_FEMA_com.sig2use)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAcom_covar = sqrt(mean((varCovar_glmm(locOffDiag) - res_FEMA_com.sig2use(locOffDiag)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAcom_sig2  = sqrt(mean((varCovar_glmm(locWithDiag) - res_FEMA_com.sig2use(locWithDiag)).^2));

        % RMSE: FEMA actual - FEMA compiled
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_beta  = sqrt(mean((res_FEMA_act.beta_hat - res_FEMA_com.beta_hat).^2));
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_SE    = sqrt(mean((res_FEMA_act.beta_se - res_FEMA_com.beta_se).^2));
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_zmat  = sqrt(mean((res_FEMA_act.zmat   - res_FEMA_com.zmat).^2));
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_var   = sqrt(mean((diag(res_FEMA_act.sig2use) - diag(res_FEMA_com.sig2use)).^2));
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_covar = sqrt(mean((res_FEMA_act.sig2use(locOffDiag) - res_FEMA_com.sig2use(locOffDiag)).^2));
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_sig2  = sqrt(mean((res_FEMA_act.sig2use(locWithDiag) - res_FEMA_com.sig2use(locWithDiag)).^2));        

        % RMSE: true - FEMA actual
        allResults{idx,reps}.RMSE_true_FEMAact_beta  = sqrt(mean((trueVals.mod_FFX - res_FEMA_act.beta_hat).^2));
        allResults{idx,reps}.RMSE_true_FEMAact_sig2  = sqrt(mean((trueVals.varCovarMatrix(locWithDiag) - res_FEMA_act.sig2use(locWithDiag)).^2));

        % RMSE: true - glmm
        allResults{idx,reps}.RMSE_true_glmm_beta  = sqrt(mean((trueVals.mod_FFX - coeff_glmm.Estimate).^2));        
        allResults{idx,reps}.RMSE_true_glmm_sig2  = sqrt(mean((trueVals.varCovarMatrix(locWithDiag) - varCovar_glmm(locWithDiag)).^2));

        % RMSE: true - FEMA compiled
        allResults{idx,reps}.RMSE_true_FEMAcom_beta  = sqrt(mean((trueVals.mod_FFX - res_FEMA_com.beta_hat).^2));
        allResults{idx,reps}.RMSE_true_FEMAcom_sig2  = sqrt(mean((trueVals.varCovarMatrix(locWithDiag) - res_FEMA_com.sig2use(locWithDiag)).^2));        

        % Convergence code
        allResults{idx,reps}.convergeCode = temp;

        % Clear up
        clear res_FEMA_act res_FEMA_com trueVals coeff_glmm varCovar_glmm
    end
end

%% Begin to compile: SSE
% Beta coefficients
all_SSE_glmm_FEMAact_beta    = cellfun(@(x) x.SSE_glmm_FEMAact_beta,    allResults);
all_SSE_glmm_FEMAcom_beta    = cellfun(@(x) x.SSE_glmm_FEMAcom_beta,    allResults);
all_SSE_FEMAact_FEMAcom_beta = cellfun(@(x) x.SSE_FEMAact_FEMAcom_beta, allResults);
all_SSE_true_FEMAact_beta    = cellfun(@(x) x.SSE_true_FEMAact_beta,    allResults);
all_SSE_true_FEMAcom_beta    = cellfun(@(x) x.SSE_true_FEMAcom_beta,    allResults);
all_SSE_true_glmm_beta       = cellfun(@(x) x.SSE_true_glmm_beta,       allResults);

% Standard error
all_SSE_glmm_FEMAact_SE    = cellfun(@(x) x.SSE_glmm_FEMAact_SE,    allResults);
all_SSE_glmm_FEMAcom_SE    = cellfun(@(x) x.SSE_glmm_FEMAcom_SE,    allResults);
all_SSE_FEMAact_FEMAcom_SE = cellfun(@(x) x.SSE_FEMAact_FEMAcom_SE, allResults);

% t/Z statistics
all_SSE_glmm_FEMAact_zmat    = cellfun(@(x) x.SSE_glmm_FEMAact_zmat,    allResults);
all_SSE_glmm_FEMAcom_zmat    = cellfun(@(x) x.SSE_glmm_FEMAcom_zmat,    allResults);
all_SSE_FEMAact_FEMAcom_zmat = cellfun(@(x) x.SSE_FEMAact_FEMAcom_zmat, allResults);

% Variance components
all_SSE_glmm_FEMAact_var    = cellfun(@(x) x.SSE_glmm_FEMAact_var,    allResults);
all_SSE_glmm_FEMAcom_var    = cellfun(@(x) x.SSE_glmm_FEMAcom_var,    allResults);
all_SSE_FEMAact_FEMAcom_var = cellfun(@(x) x.SSE_FEMAact_FEMAcom_var, allResults);

% Covariance components
all_SSE_glmm_FEMAact_covar    = cellfun(@(x) x.SSE_glmm_FEMAact_covar,    allResults);
all_SSE_glmm_FEMAcom_covar    = cellfun(@(x) x.SSE_glmm_FEMAcom_covar,    allResults);
all_SSE_FEMAact_FEMAcom_covar = cellfun(@(x) x.SSE_FEMAact_FEMAcom_covar, allResults);

% Variance-covariance matrix
all_SSE_glmm_FEMAact_sig2    = cellfun(@(x) x.SSE_glmm_FEMAact_sig2,    allResults);
all_SSE_glmm_FEMAcom_sig2    = cellfun(@(x) x.SSE_glmm_FEMAcom_sig2,    allResults);
all_SSE_FEMAact_FEMAcom_sig2 = cellfun(@(x) x.SSE_FEMAact_FEMAcom_sig2, allResults);
all_SSE_true_FEMAact_sig2    = cellfun(@(x) x.SSE_true_FEMAact_sig2,    allResults);
all_SSE_true_FEMAcom_sig2    = cellfun(@(x) x.SSE_true_FEMAcom_sig2,    allResults);
all_SSE_true_glmm_sig2       = cellfun(@(x) x.SSE_true_glmm_sig2,       allResults);

% Convergence code
all_converge  = cellfun(@(x) x.convergeCode, allResults);

%% Begin to compile: RMSE
% Beta coefficients
all_RMSE_glmm_FEMAact_beta    = cellfun(@(x) x.RMSE_glmm_FEMAact_beta,    allResults);
all_RMSE_glmm_FEMAcom_beta    = cellfun(@(x) x.RMSE_glmm_FEMAcom_beta,    allResults);
all_RMSE_FEMAact_FEMAcom_beta = cellfun(@(x) x.RMSE_FEMAact_FEMAcom_beta, allResults);
all_RMSE_true_FEMAact_beta    = cellfun(@(x) x.RMSE_true_FEMAact_beta,    allResults);
all_RMSE_true_FEMAcom_beta    = cellfun(@(x) x.RMSE_true_FEMAcom_beta,    allResults);
all_RMSE_true_glmm_beta       = cellfun(@(x) x.RMSE_true_glmm_beta,       allResults);

% Standard error
all_RMSE_glmm_FEMAact_SE    = cellfun(@(x) x.RMSE_glmm_FEMAact_SE,    allResults);
all_RMSE_glmm_FEMAcom_SE    = cellfun(@(x) x.RMSE_glmm_FEMAcom_SE,    allResults);
all_RMSE_FEMAact_FEMAcom_SE = cellfun(@(x) x.RMSE_FEMAact_FEMAcom_SE, allResults);

% t/Z statistics
all_RMSE_glmm_FEMAact_zmat    = cellfun(@(x) x.RMSE_glmm_FEMAact_zmat,    allResults);
all_RMSE_glmm_FEMAcom_zmat    = cellfun(@(x) x.RMSE_glmm_FEMAcom_zmat,    allResults);
all_RMSE_FEMAact_FEMAcom_zmat = cellfun(@(x) x.RMSE_FEMAact_FEMAcom_zmat, allResults);

% Variance components
all_RMSE_glmm_FEMAact_var    = cellfun(@(x) x.RMSE_glmm_FEMAact_var,    allResults);
all_RMSE_glmm_FEMAcom_var    = cellfun(@(x) x.RMSE_glmm_FEMAcom_var,    allResults);
all_RMSE_FEMAact_FEMAcom_var = cellfun(@(x) x.RMSE_FEMAact_FEMAcom_var, allResults);

% Covariance components
all_RMSE_glmm_FEMAact_covar    = cellfun(@(x) x.RMSE_glmm_FEMAact_covar,    allResults);
all_RMSE_glmm_FEMAcom_covar    = cellfun(@(x) x.RMSE_glmm_FEMAcom_covar,    allResults);
all_RMSE_FEMAact_FEMAcom_covar = cellfun(@(x) x.RMSE_FEMAact_FEMAcom_covar, allResults);

% Variance-covariance matrix
all_RMSE_glmm_FEMAact_sig2    = cellfun(@(x) x.RMSE_glmm_FEMAact_sig2,    allResults);
all_RMSE_glmm_FEMAcom_sig2    = cellfun(@(x) x.RMSE_glmm_FEMAcom_sig2,    allResults);
all_RMSE_FEMAact_FEMAcom_sig2 = cellfun(@(x) x.RMSE_FEMAact_FEMAcom_sig2, allResults);
all_RMSE_true_FEMAact_sig2    = cellfun(@(x) x.RMSE_true_FEMAact_sig2,    allResults);
all_RMSE_true_FEMAcom_sig2    = cellfun(@(x) x.RMSE_true_FEMAcom_sig2,    allResults);
all_RMSE_true_glmm_sig2       = cellfun(@(x) x.RMSE_true_glmm_sig2,       allResults);

%% Experimental detail
all_var_RFX = cellfun(@(x) str2double(x.ExpName(regexpi(x.ExpName, 'varRFX', 'end')+2:regexpi(x.ExpName, 'varRFX', 'end')+5)), allResults);
all_var_FFX = cellfun(@(x) str2double(x.ExpName(regexpi(x.ExpName, 'varFFX', 'end')+2:regexpi(x.ExpName, 'varFFX', 'end')+5)), allResults);
all_var_eps = cellfun(@(x) str2double(x.ExpName(regexpi(x.ExpName, 'varEPS', 'end')+2:regexpi(x.ExpName, 'varEPS', 'end')+5)), allResults);

%% Save results
save(fullfile(saveLoc, 'summary_exp001.mat'));

% %% Put results together
% % colNoise = [255,255,217; 237,248,177; 199,233,180; 127,205,187; ...
% %             65,182,196;  29,145,192;  34,94,168;   12,44,132]./255;
% colNoise = [255,255,204; 199,233,180; 127,205,187; 65,182,196; 29,145,192; 34,94,168; 12,44,132]./255;
% locConv  = find(all_converge == 0);
% locNPD   = find(all_converge == 1);
% locIter  = find(all_converge == 2);
% locFalse = find(all_converge == 3);
% 
% %% Make figures: SSE
% zStr = 'Sum of squared differences';
% 
% % Comparison with glmmTMB
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_SSE_beta, '\beta: glmmTMB vs. FEMA', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_SSE_compare_beta.png');
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_SSE_zmat, 'Z: glmmTMB vs. FEMA', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_SSE_compare_Zscore.png');
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_SSE_se, 'SE: glmmTMB vs. FEMA', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_SSE_compare_betaSE.png');
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_SSE_sig2, 'varCovar: glmmTMB vs. FEMA', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_SSE_compare_sigma2.png');
% 
% % Comparison with truth: glmmTMB
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_SSE_true_beta_glmm, '\beta: Truth vs. glmmTMB', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_SSE_compareTruth_glmmTMB_beta.png');
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_SSE_true_sig2_glmm, 'varCovar: Truth vs. glmmTMB', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_SSE_compareTruth_glmmTMB_sig2.png');
% 
% % Comparison with truth: FEMA
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_SSE_true_beta_fema, '\beta: Truth vs. FEMA', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_SSE_compareTruth_FEMA_beta.png', false);
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_SSE_true_sig2_fema, 'varCovar: Truth vs. FEMA', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_SSE_compareTruth_FEMA_sig2.png', false);
% 
% %% Nake figures: RMSE
% zStr = 'RMSE';
% 
% % Comparison with glmmTMB
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_RMSE_beta, '\beta: glmmTMB vs. FEMA', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_RMSE_compare_beta.png');
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_RMSE_zmat, 'Z: glmmTMB vs. FEMA', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_RMSE_compare_Zscore.png');
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_RMSE_se, 'SE: glmmTMB vs. FEMA', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_RMSE_compare_betaSE.png');
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_RMSE_sig2, 'varCovar: glmmTMB vs. FEMA', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_RMSE_compare_sigma2.png');
% 
% % Comparison with truth: glmmTMB
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_RMSE_true_beta_glmm, '\beta: Truth vs. glmmTMB', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_RMSE_compareTruth_glmmTMB_beta.png');
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_RMSE_true_sig2_glmm, 'varCovar: Truth vs. glmmTMB', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_RMSE_compareTruth_glmmTMB_sig2.png');
% 
% % Comparison with truth: FEMA
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_RMSE_true_beta_fema, '\beta: Truth vs. FEMA', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_RMSE_compareTruth_FEMA_beta.png', false);
% plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, all_RMSE_true_sig2_fema, 'varCovar: Truth vs. FEMA', zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, 'exp001_summary_RMSE_compareTruth_FEMA_sig2.png', false);
% 
% function plotRoutine(all_var_RFX, all_var_FFX, all_var_eps, toPlot, str, zStr, colNoise, locConv, locNPD, locIter, locFalse, saveLoc, toSave, doLegend)
% 
% if not(exist('doLegend', 'var'))
%     doLegend = true;
% end
% 
% fig  = figure('Units', 'centimeters', 'Position', [10 10 12 10]);
% if doLegend
%     allH = tight_subplot(1, 1, [0.02 0.04], [0.02 0.05], [0.12 0.04]);
% else
%     allH = tight_subplot(1, 1, [0.02 0.04], [0.04 0.05], [0.12 0.04]);
% end
% 
% if doLegend
%     if ~isempty(locConv)
%         swarmchart3(allH(1), all_var_RFX(locConv), all_var_FFX(locConv), toPlot(locConv), 20, all_var_eps(locConv), 'filled', 'Marker', 'o');
%     end
%     hold(allH(1), 'on');
%     if ~isempty(locNPD)
%         swarmchart3(allH(1), all_var_RFX(locNPD), all_var_FFX(locNPD), toPlot(locNPD), 40, all_var_eps(locNPD), 'Marker', 'diamond');
%     end
% 
%     if ~isempty(locIter)
%         swarmchart3(allH(1), all_var_RFX(locIter), all_var_FFX(locIter), toPlot(locIter), 40, all_var_eps(locIter), 'Marker', 'square');
%     end
% 
%     if ~isempty(locFalse)
%         swarmchart3(allH(1), all_var_RFX(locFalse), all_var_FFX(locFalse), toPlot(locFalse), 40, all_var_eps(locFalse), 'Marker', 'pentagram');
%     end
% 
%     d = colormap(allH(1), flipud(colNoise));
%     xlim([0 1]);
%     ylim([0 1]);
%     xlabel(allH(1), 'var_{RFX}', 'FontWeight', 'bold');
%     ylabel(allH(1), 'var_{FFX}', 'FontWeight', 'bold');
%     zlabel(allH(1), zStr, 'FontWeight', 'bold');
%     title(allH(1), str, 'FontSize', 10, 'FontWeight','normal');
%     % title(allH(1), '\beta: glmmTMB vs. FEMA', 'FontSize', 10, 'FontWeight','normal');
%     h = colorbar(allH(1), 'southoutside');
%     h.Label.String = 'Var_{Noise} = 1 - (Var_{FFX} + Var_{RFX})';
%     % allH(1).ZAxis.Exponent = 0;
% 
%     xticks(allH(1), 0.1:0.1:1);
%     yticks(allH(1), 0.1:0.1:1);
% 
%     allH(1).XAxis.FontSize = 9;
%     allH(1).YAxis.FontSize = 9;
%     allH(1).ZAxis.FontSize = 9;
% 
%     % Ghost markers
%     l1 = scatter3(allH(1), NaN, NaN, NaN, 90, 'Marker', 'o', 'MarkerEdgeColor', 'k');
%     l2 = scatter3(allH(1), NaN, NaN, NaN, 90, 'Marker', 'diamond', 'MarkerEdgeColor', 'k');
%     l3 = scatter3(allH(1), NaN, NaN, NaN, 90, 'Marker', 'square', 'MarkerEdgeColor', 'k');
%     l4 = scatter3(allH(1), NaN, NaN, NaN, 90, 'Marker', 'pentagram', 'MarkerEdgeColor', 'k');
% 
%     lText = {'Converged', 'Non-positive definite', 'Iteration limit', 'False convergence'};
%     ll    = legend(allH(1), [l1, l2, l3, l4], lText, 'Location', 'southoutside', 'Box', 'off', 'NumColumns', 2, 'FontSize', 10);
% else
%     swarmchart3(allH(1), all_var_RFX(:), all_var_FFX(:), toPlot(:), 20, all_var_eps(:), 'filled', 'Marker', 'o');
%     d = colormap(allH(1), flipud(colNoise));
%     xlim([0 1]);
%     ylim([0 1]);
%     xlabel(allH(1), 'var_{RFX}', 'FontWeight', 'bold');
%     ylabel(allH(1), 'var_{FFX}', 'FontWeight', 'bold');
%     zlabel(allH(1), zStr, 'FontWeight', 'bold');
%     title(allH(1), str, 'FontSize', 10, 'FontWeight','normal');
%     % title(allH(1), '\beta: glmmTMB vs. FEMA', 'FontSize', 10, 'FontWeight','normal');
%     h = colorbar(allH(1), 'southoutside');
%     h.Label.String = 'Var_{Noise} = 1 - (Var_{FFX} + Var_{RFX})';
%     % allH(1).ZAxis.Exponent = 0;
% 
%     xticks(allH(1), 0.1:0.1:1);
%     yticks(allH(1), 0.1:0.1:1);
% 
%     allH(1).XAxis.FontSize = 9;
%     allH(1).YAxis.FontSize = 9;
%     allH(1).ZAxis.FontSize = 9;
% end
% 
% allH(1).XLabel.Rotation = 90 - abs(allH(1).XAxis.TickLabelRotation);
% allH(1).YLabel.Rotation = -1 * (90 - abs(allH(1).XAxis.TickLabelRotation));
% 
% print(fullfile(saveLoc, toSave), '-dpng', '-r600');
% close(fig);
% end

%%
% %% Put results together
% fig = figure('Units', 'centimeters', 'Position', [10 10 16 10]);
% % colNoise = [255,255,217; 237,248,177; 199,233,180; 127,205,187; ...
% %             65,182,196;  29,145,192;  34,94,168;   12,44,132]./255;
% colNoise = [255,255,204; 199,233,180; 127,205,187; 65,182,196; ...
%             29,145,192;  34,94,168;   12,44,132]./255;
% swarmchart3(all_var_RFX(:), all_var_FFX(:), all_SSE_sig2(:), 10, all_var_eps(:), 'filled');
% d = colormap(flipud(colNoise));
% xlim([0 1]);
% ylim([0 1]);
% xlabel('var_{RFX}');
% ylabel('var_{FFX}');
% zlabel('Sum of squared differences');
% title('Variance-covariance parameters: glmmTMB vs. FEMA');
% h = colorbar('southoutside');
% h.Label.String = 'Var_{Noise}';
% ax = gca;
% ax.ZAxis.Exponent = 0;
% print('/ess/p697/cluster/users/parekh/2025-01-13_FEMA_unstructured_experiments/exp001_summary_compare_sig2.png', '-dpng', '-r600');
% close(fig);
% 
% %% Put results together
% fig = figure('Units', 'centimeters', 'Position', [10 10 16 10]);
% % colNoise = [255,255,217; 237,248,177; 199,233,180; 127,205,187; ...
% %             65,182,196;  29,145,192;  34,94,168;   12,44,132]./255;
% colNoise = [255,255,204; 199,233,180; 127,205,187; 65,182,196; ...
%             29,145,192;  34,94,168;   12,44,132]./255;
% swarmchart3(all_var_RFX(:), all_var_FFX(:), all_SSE_zmat(:), 10, all_var_eps(:), 'filled');
% d = colormap(flipud(colNoise));
% xlim([0 1]);
% ylim([0 1]);
% xlabel('var_{RFX}');
% ylabel('var_{FFX}');
% zlabel('Sum of squared differences');
% title('Z score: glmmTMB vs. FEMA');
% h = colorbar('southoutside');
% h.Label.String = 'Var_{Noise}';
% ax = gca;
% ax.ZAxis.Exponent = 0;
% print('/ess/p697/cluster/users/parekh/2025-01-13_FEMA_unstructured_experiments/exp001_summary_compare_zmat.png', '-dpng', '-r600');
% close(fig);

% %%
% fig  = figure('Units', 'centimeters', 'Position', [10 10 12 10]);
% allH = tight_subplot(1, 1, [0.02 0.04], [0.02 0.05], [0.18 0.04]);
% 
% if ~isempty(locConv)
%     swarmchart3(allH(1), all_var_RFX(locConv), all_var_FFX(locConv), all_SSE_beta(locConv), 40, all_var_eps(locConv), 'Marker', 'o');
% end
% hold(allH(1), 'on');
% if ~isempty(locNPD)
%     swarmchart3(allH(1), all_var_RFX(locNPD), all_var_FFX(locNPD), all_SSE_beta(locNPD), 40, all_var_eps(locNPD), 'Marker', '+');
% end
% 
% if ~isempty(locIter)
%     swarmchart3(allH(1), all_var_RFX(locIter), all_var_FFX(locIter), all_SSE_beta(locIter), 40, all_var_eps(locIter), 'filled', 'Marker', 'square');
% end
% 
% if ~isempty(locFalse)
%     swarmchart3(allH(1), all_var_RFX(locFalse), all_var_FFX(locFalse), all_SSE_beta(locFalse), 40, all_var_eps(locFalse), 'filled', 'Marker', 'pentagram');
% end
% 
% d = colormap(allH(1), flipud(colNoise));
% xlim([0 1]);
% ylim([0 1]);
% xlabel(allH(1), 'var_{RFX}', 'FontWeight', 'bold');
% ylabel(allH(1), 'var_{FFX}', 'FontWeight', 'bold');
% zlabel(allH(1), 'Sum of squared differences', 'FontWeight', 'bold');
% title(allH(1), '\beta: glmmTMB vs. FEMA', 'FontSize', 10, 'FontWeight','normal');
% h = colorbar(allH(1), 'southoutside');
% h.Label.String = 'Var_{Noise} = 1 - (Var_{FFX} + Var_{RFX})';
% % allH(1).ZAxis.Exponent = 0;
% 
% allH(1).XAxis.FontSize = 9;
% allH(1).YAxis.FontSize = 9;
% allH(1).ZAxis.FontSize = 9;
% 
% % Ghost markers
% l1 = scatter3(allH(1), NaN, NaN, NaN, 90, 'Marker', 'o', 'MarkerEdgeColor', 'k');
% l2 = scatter3(allH(1), NaN, NaN, NaN, 90, 'Marker', '+', 'MarkerEdgeColor', 'k');
% l3 = scatter3(allH(1), NaN, NaN, NaN, 90, 'Marker', 'square', 'MarkerEdgeColor', 'k');
% l4 = scatter3(allH(1), NaN, NaN, NaN, 90, 'Marker', 'pentagram', 'MarkerEdgeColor', 'k');
% 
% lText = {'Converged', 'Non-positive definite', 'Iteration limit', 'False convergence'};
% ll    = legend(allH(1), [l1, l2, l3, l4], lText, 'Location', 'southoutside', 'Box', 'off', 'NumColumns', 2, 'FontSize', 10);
% print('/ess/p697/cluster/users/parekh/2025-01-13_FEMA_unstructured_experiments/summary/exp001_summary_compare_beta.png', '-dpng', '-r600');
% close(fig);
