addpath('/ess/p697/cluster/users/parekh/software/tight_subplot');
dirWork = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/exp002_randCov_same_FSE';
saveLoc = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/summary';

if not(exist(saveLoc, 'dir'))
    mkdir(saveLoc);
end

listExp     = dir(fullfile(dirWork, '0*'));
allResults  = cell(length(listExp), 50);
numVisits   = 5;
locOffDiag  = find(tril(ones(numVisits),-1));
locWithDiag = find(tril(ones(numVisits)));
locDiag     = find(eye(numVisits));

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
        trueVals      = load(fullfile(dirWork, listExp(idx).name, strrep(basename, '.mat', '_file_settings.mat')), 'mod_FFX', 'varCovarMatrix*', 'curr_var_*');
        coeff_glmm    = readtable(fullfile(dirWork,  listExp(idx).name, ['glmmTMB_coefficients-', strrep(basename, '.mat', '.csv')]));
        varCovar_FID_glmm = readmatrix(fullfile(dirWork, listExp(idx).name, ['glmmTMB_varCovar-FID-', strrep(basename, '.mat', '.csv')]));
        varCovar_IID_glmm = readmatrix(fullfile(dirWork, listExp(idx).name, ['glmmTMB_varCovar-IID-', strrep(basename, '.mat', '.csv')]));

        % Scaling the trueVals
        trueVals.varCovarMatrix_family = trueVals.varCovarMatrix_family .* trueVals.curr_var_family;
        trueVals.varCovarMatrix_subj   = (trueVals.varCovarMatrix_subj  .* trueVals.curr_var_subj) + eye(5) .* trueVals.curr_var_eps;
        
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

        % Scale FEMA sig2mat
        res_FEMA_act.sig2use_FID  = squeeze(res_FEMA_act.sig2mat(:,:,1)) .* res_FEMA_act.sig2tvec;
        res_FEMA_act.sig2use_IID  = squeeze(res_FEMA_act.sig2mat(:,:,2)) .* res_FEMA_act.sig2tvec;

        res_FEMA_com.sig2use_FID  = squeeze(res_FEMA_com.sig2mat(:,:,1)) .* res_FEMA_com.sig2tvec;
        res_FEMA_com.sig2use_IID  = squeeze(res_FEMA_com.sig2mat(:,:,2)) .* res_FEMA_com.sig2tvec;

        allResults{idx,reps}.groundTruth            = trueVals;
        allResults{idx,reps}.res_FEMA_act           = res_FEMA_act;
        allResults{idx,reps}.res_FEMA_com           = res_FEMA_com;
        allResults{idx,reps}.res_glmm_coeff         = coeff_glmm;
        allResults{idx,reps}.res_glmm_varCovar_FID  = varCovar_FID_glmm;
        allResults{idx,reps}.res_glmm_varCovar_IID  = varCovar_IID_glmm;
        allResults{idx,reps}.ExpName                = listExp(idx).name;
        allResults{idx,reps}.RepName                = listReps(reps).name;

        % Calculate sum of squared differences: glmm - FEMA actual
        allResults{idx,reps}.SSE_glmm_FEMAact_beta      = sum((coeff_glmm.Estimate - res_FEMA_act.beta_hat).^2);
        allResults{idx,reps}.SSE_glmm_FEMAact_SE        = sum((coeff_glmm.Std_Error - res_FEMA_act.beta_se).^2);
        allResults{idx,reps}.SSE_glmm_FEMAact_zmat      = sum((coeff_glmm.zValue   - res_FEMA_act.zmat).^2);
        allResults{idx,reps}.SSE_glmm_FEMAact_var_FID   = sum((diag(varCovar_FID_glmm) - diag(res_FEMA_act.sig2use_FID)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAact_var_IID   = sum((diag(varCovar_IID_glmm) - diag(res_FEMA_act.sig2use_IID)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAact_covar_FID = sum((varCovar_FID_glmm(locOffDiag) - res_FEMA_act.sig2use_FID(locOffDiag)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAact_covar_IID = sum((varCovar_IID_glmm(locOffDiag) - res_FEMA_act.sig2use_IID(locOffDiag)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAact_sig2_FID  = sum((varCovar_FID_glmm(locWithDiag) - res_FEMA_act.sig2use_FID(locWithDiag)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAact_sig2_IID  = sum((varCovar_IID_glmm(locWithDiag) - res_FEMA_act.sig2use_IID(locWithDiag)).^2);

        % Calculate sum of squared differences: glmm - FEMA compiled
        allResults{idx,reps}.SSE_glmm_FEMAcom_beta      = sum((coeff_glmm.Estimate - res_FEMA_com.beta_hat).^2);
        allResults{idx,reps}.SSE_glmm_FEMAcom_SE        = sum((coeff_glmm.Std_Error - res_FEMA_com.beta_se).^2);
        allResults{idx,reps}.SSE_glmm_FEMAcom_zmat      = sum((coeff_glmm.zValue   - res_FEMA_com.zmat).^2);
        allResults{idx,reps}.SSE_glmm_FEMAcom_var_FID   = sum((diag(varCovar_FID_glmm) - diag(res_FEMA_com.sig2use_FID)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAcom_var_IID   = sum((diag(varCovar_IID_glmm) - diag(res_FEMA_com.sig2use_IID)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAcom_covar_FID = sum((varCovar_FID_glmm(locOffDiag) - res_FEMA_com.sig2use_FID(locOffDiag)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAcom_covar_IID = sum((varCovar_IID_glmm(locOffDiag) - res_FEMA_com.sig2use_IID(locOffDiag)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAcom_sig2_FID  = sum((varCovar_FID_glmm(locWithDiag) - res_FEMA_com.sig2use_FID(locWithDiag)).^2);
        allResults{idx,reps}.SSE_glmm_FEMAcom_sig2_IID  = sum((varCovar_IID_glmm(locWithDiag) - res_FEMA_com.sig2use_IID(locWithDiag)).^2);

        % Calculate sum of squared differences: FEMA actual - FEMA compiled
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_beta       = sum((res_FEMA_act.beta_hat - res_FEMA_com.beta_hat).^2);
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_SE         = sum((res_FEMA_act.beta_se - res_FEMA_com.beta_se).^2);
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_zmat       = sum((res_FEMA_act.zmat   - res_FEMA_com.zmat).^2);
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_var_FID    = sum((diag(res_FEMA_act.sig2use_FID) - diag(res_FEMA_com.sig2use_FID)).^2);
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_var_IID    = sum((diag(res_FEMA_act.sig2use_IID) - diag(res_FEMA_com.sig2use_IID)).^2);
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_covar_FID  = sum((res_FEMA_act.sig2use_FID(locOffDiag) - res_FEMA_com.sig2use_FID(locOffDiag)).^2);
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_covar_IID  = sum((res_FEMA_act.sig2use_IID(locOffDiag) - res_FEMA_com.sig2use_IID(locOffDiag)).^2);
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_sig2_FID   = sum((res_FEMA_act.sig2use_FID(locWithDiag) - res_FEMA_com.sig2use_FID(locWithDiag)).^2);
        allResults{idx,reps}.SSE_FEMAact_FEMAcom_sig2_IID   = sum((res_FEMA_act.sig2use_IID(locWithDiag) - res_FEMA_com.sig2use_IID(locWithDiag)).^2);

        % Calculate sum of squared differences: true - FEMA actual
        allResults{idx,reps}.SSE_true_FEMAact_beta      = sum((trueVals.mod_FFX - res_FEMA_act.beta_hat).^2);
        allResults{idx,reps}.SSE_true_FEMAact_sig2_FID  = sum((trueVals.varCovarMatrix_family(locWithDiag) - res_FEMA_act.sig2use_FID(locWithDiag)).^2);
        allResults{idx,reps}.SSE_true_FEMAact_sig2_IID  = sum((trueVals.varCovarMatrix_subj(locWithDiag) - res_FEMA_act.sig2use_IID(locWithDiag)).^2);

        % Calculate sum of squared differences: true - glmmTMB
        allResults{idx,reps}.SSE_true_glmm_beta     = sum((trueVals.mod_FFX - coeff_glmm.Estimate).^2);
        allResults{idx,reps}.SSE_true_glmm_sig2_FID = sum((trueVals.varCovarMatrix_family(locWithDiag) - varCovar_FID_glmm(locWithDiag)).^2);
        allResults{idx,reps}.SSE_true_glmm_sig2_IID = sum((trueVals.varCovarMatrix_subj(locWithDiag) - varCovar_IID_glmm(locWithDiag)).^2);

        % Calculate sum of squared differences: true - FEMA compiled
        allResults{idx,reps}.SSE_true_FEMAcom_beta      = sum((trueVals.mod_FFX - res_FEMA_com.beta_hat).^2);
        allResults{idx,reps}.SSE_true_FEMAcom_sig2_FID  = sum((trueVals.varCovarMatrix_family(locWithDiag) - res_FEMA_com.sig2use_FID(locWithDiag)).^2);
        allResults{idx,reps}.SSE_true_FEMAcom_sig2_IID  = sum((trueVals.varCovarMatrix_subj(locWithDiag) - res_FEMA_com.sig2use_IID(locWithDiag)).^2);
       
        % Calculate root mean squared error - this is the mean over the
        % fixed effects; could additionally be meaned over repeats to get
        % the mean and standard deviation of RMSE
        % RMSE: glmm - FEMA actual
        allResults{idx,reps}.RMSE_glmm_FEMAact_beta      = sqrt(mean((coeff_glmm.Estimate - res_FEMA_act.beta_hat).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAact_SE        = sqrt(mean((coeff_glmm.Std_Error - res_FEMA_act.beta_se).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAact_zmat      = sqrt(mean((coeff_glmm.zValue   - res_FEMA_act.zmat).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAact_var_FID   = sqrt(mean((diag(varCovar_FID_glmm) - diag(res_FEMA_act.sig2use_FID)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAact_var_IID   = sqrt(mean((diag(varCovar_IID_glmm) - diag(res_FEMA_act.sig2use_IID)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAact_covar_FID = sqrt(mean((varCovar_FID_glmm(locOffDiag) - res_FEMA_act.sig2use_FID(locOffDiag)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAact_covar_IID = sqrt(mean((varCovar_IID_glmm(locOffDiag) - res_FEMA_act.sig2use_IID(locOffDiag)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAact_sig2_FID  = sqrt(mean((varCovar_FID_glmm(locWithDiag) - res_FEMA_act.sig2use_FID(locWithDiag)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAact_sig2_IID  = sqrt(mean((varCovar_IID_glmm(locWithDiag) - res_FEMA_act.sig2use_IID(locWithDiag)).^2));

        % RMSE: glmm - FEMA compiled
        allResults{idx,reps}.RMSE_glmm_FEMAcom_beta      = sqrt(mean((coeff_glmm.Estimate - res_FEMA_com.beta_hat).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAcom_SE        = sqrt(mean((coeff_glmm.Std_Error - res_FEMA_com.beta_se).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAcom_zmat      = sqrt(mean((coeff_glmm.zValue   - res_FEMA_com.zmat).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAcom_var_FID   = sqrt(mean((diag(varCovar_FID_glmm) - diag(res_FEMA_com.sig2use_FID)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAcom_var_IID   = sqrt(mean((diag(varCovar_IID_glmm) - diag(res_FEMA_com.sig2use_IID)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAcom_covar_FID = sqrt(mean((varCovar_FID_glmm(locOffDiag) - res_FEMA_com.sig2use_FID(locOffDiag)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAcom_covar_IID = sqrt(mean((varCovar_IID_glmm(locOffDiag) - res_FEMA_com.sig2use_IID(locOffDiag)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAcom_sig2_FID  = sqrt(mean((varCovar_FID_glmm(locWithDiag) - res_FEMA_com.sig2use_FID(locWithDiag)).^2));
        allResults{idx,reps}.RMSE_glmm_FEMAcom_sig2_IID  = sqrt(mean((varCovar_IID_glmm(locWithDiag) - res_FEMA_com.sig2use_IID(locWithDiag)).^2));

        % RMSE: FEMA actual - FEMA compiled
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_beta      = sqrt(mean((res_FEMA_act.beta_hat - res_FEMA_com.beta_hat).^2));
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_SE        = sqrt(mean((res_FEMA_act.beta_se - res_FEMA_com.beta_se).^2));
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_zmat      = sqrt(mean((res_FEMA_act.zmat   - res_FEMA_com.zmat).^2));
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_var_FID   = sqrt(mean((diag(res_FEMA_act.sig2use_FID) - diag(res_FEMA_com.sig2use_FID)).^2));
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_var_IID   = sqrt(mean((diag(res_FEMA_act.sig2use_IID) - diag(res_FEMA_com.sig2use_IID)).^2));
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_covar_FID = sqrt(mean((res_FEMA_act.sig2use_FID(locOffDiag) - res_FEMA_com.sig2use_FID(locOffDiag)).^2));
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_covar_IID = sqrt(mean((res_FEMA_act.sig2use_IID(locOffDiag) - res_FEMA_com.sig2use_IID(locOffDiag)).^2));
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_sig2_FID  = sqrt(mean((res_FEMA_act.sig2use_FID(locWithDiag) - res_FEMA_com.sig2use_FID(locWithDiag)).^2));
        allResults{idx,reps}.RMSE_FEMAact_FEMAcom_sig2_IID  = sqrt(mean((res_FEMA_act.sig2use_IID(locWithDiag) - res_FEMA_com.sig2use_IID(locWithDiag)).^2));

        % RMSE: true - FEMA actual
        allResults{idx,reps}.RMSE_true_FEMAact_beta     = sqrt(mean((trueVals.mod_FFX - res_FEMA_act.beta_hat).^2));
        allResults{idx,reps}.RMSE_true_FEMAact_sig2_FID = sqrt(mean((trueVals.varCovarMatrix_family(locWithDiag) - res_FEMA_act.sig2use_FID(locWithDiag)).^2));
        allResults{idx,reps}.RMSE_true_FEMAact_sig2_IID = sqrt(mean((trueVals.varCovarMatrix_subj(locWithDiag) - res_FEMA_act.sig2use_IID(locWithDiag)).^2));

        % RMSE: true - glmm
        allResults{idx,reps}.RMSE_true_glmm_beta      = sqrt(mean((trueVals.mod_FFX - coeff_glmm.Estimate).^2));        
        allResults{idx,reps}.RMSE_true_glmm_sig2_FID  = sqrt(mean((trueVals.varCovarMatrix_family(locWithDiag) - varCovar_FID_glmm(locWithDiag)).^2));
        allResults{idx,reps}.RMSE_true_glmm_sig2_IID  = sqrt(mean((trueVals.varCovarMatrix_subj(locWithDiag) - varCovar_IID_glmm(locWithDiag)).^2));

        % RMSE: true - FEMA compiled
        allResults{idx,reps}.RMSE_true_FEMAcom_beta     = sqrt(mean((trueVals.mod_FFX - res_FEMA_com.beta_hat).^2));
        allResults{idx,reps}.RMSE_true_FEMAcom_sig2_FID = sqrt(mean((trueVals.varCovarMatrix_family(locWithDiag) - res_FEMA_com.sig2use_FID(locWithDiag)).^2));
        allResults{idx,reps}.RMSE_true_FEMAcom_sig2_IID = sqrt(mean((trueVals.varCovarMatrix_subj(locWithDiag) - res_FEMA_com.sig2use_IID(locWithDiag)).^2));

        % Convergence code
        allResults{idx,reps}.convergeCode = temp;

        % Clear up
        clear res_FEMA_act res_FEMA_com trueVals coeff_glmm varCovar_FID_glmm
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
all_SSE_glmm_FEMAact_var_FID    = cellfun(@(x) x.SSE_glmm_FEMAact_var_FID,    allResults);
all_SSE_glmm_FEMAcom_var_FID    = cellfun(@(x) x.SSE_glmm_FEMAcom_var_FID,    allResults);
all_SSE_FEMAact_FEMAcom_var_FID = cellfun(@(x) x.SSE_FEMAact_FEMAcom_var_FID, allResults);

all_SSE_glmm_FEMAact_var_IID    = cellfun(@(x) x.SSE_glmm_FEMAact_var_IID,    allResults);
all_SSE_glmm_FEMAcom_var_IID    = cellfun(@(x) x.SSE_glmm_FEMAcom_var_IID,    allResults);
all_SSE_FEMAact_FEMAcom_var_IID = cellfun(@(x) x.SSE_FEMAact_FEMAcom_var_IID, allResults);

% Covariance components
all_SSE_glmm_FEMAact_covar_FID    = cellfun(@(x) x.SSE_glmm_FEMAact_covar_FID,    allResults);
all_SSE_glmm_FEMAcom_covar_FID    = cellfun(@(x) x.SSE_glmm_FEMAcom_covar_FID,    allResults);
all_SSE_FEMAact_FEMAcom_covar_FID = cellfun(@(x) x.SSE_FEMAact_FEMAcom_covar_FID, allResults);

all_SSE_glmm_FEMAact_covar_IID    = cellfun(@(x) x.SSE_glmm_FEMAact_covar_IID,    allResults);
all_SSE_glmm_FEMAcom_covar_IID    = cellfun(@(x) x.SSE_glmm_FEMAcom_covar_IID,    allResults);
all_SSE_FEMAact_FEMAcom_covar_IID = cellfun(@(x) x.SSE_FEMAact_FEMAcom_covar_IID, allResults);

% Variance-covariance matrix
all_SSE_glmm_FEMAact_sig2_FID    = cellfun(@(x) x.SSE_glmm_FEMAact_sig2_FID,    allResults);
all_SSE_glmm_FEMAact_sig2_IID    = cellfun(@(x) x.SSE_glmm_FEMAact_sig2_IID,    allResults);

all_SSE_glmm_FEMAcom_sig2_FID    = cellfun(@(x) x.SSE_glmm_FEMAcom_sig2_FID,    allResults);
all_SSE_glmm_FEMAcom_sig2_IID    = cellfun(@(x) x.SSE_glmm_FEMAcom_sig2_IID,    allResults);

all_SSE_FEMAact_FEMAcom_sig2_FID = cellfun(@(x) x.SSE_FEMAact_FEMAcom_sig2_FID, allResults);
all_SSE_FEMAact_FEMAcom_sig2_IID = cellfun(@(x) x.SSE_FEMAact_FEMAcom_sig2_IID, allResults);

all_SSE_true_FEMAact_sig2_FID    = cellfun(@(x) x.SSE_true_FEMAact_sig2_FID,    allResults);
all_SSE_true_FEMAact_sig2_IID    = cellfun(@(x) x.SSE_true_FEMAact_sig2_IID,    allResults);

all_SSE_true_FEMAcom_sig2_FID    = cellfun(@(x) x.SSE_true_FEMAcom_sig2_FID,    allResults);
all_SSE_true_FEMAcom_sig2_IID    = cellfun(@(x) x.SSE_true_FEMAcom_sig2_IID,    allResults);

all_SSE_true_glmm_sig2_FID       = cellfun(@(x) x.SSE_true_glmm_sig2_FID,       allResults);
all_SSE_true_glmm_sig2_IID       = cellfun(@(x) x.SSE_true_glmm_sig2_IID,       allResults);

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
all_RMSE_glmm_FEMAact_var_FID    = cellfun(@(x) x.RMSE_glmm_FEMAact_var_FID,    allResults);
all_RMSE_glmm_FEMAcom_var_FID    = cellfun(@(x) x.RMSE_glmm_FEMAcom_var_FID,    allResults);
all_RMSE_FEMAact_FEMAcom_var_FID = cellfun(@(x) x.RMSE_FEMAact_FEMAcom_var_FID, allResults);

all_RMSE_glmm_FEMAact_var_IID    = cellfun(@(x) x.RMSE_glmm_FEMAact_var_IID,    allResults);
all_RMSE_glmm_FEMAcom_var_IID    = cellfun(@(x) x.RMSE_glmm_FEMAcom_var_IID,    allResults);
all_RMSE_FEMAact_FEMAcom_var_IID = cellfun(@(x) x.RMSE_FEMAact_FEMAcom_var_IID, allResults);

% Covariance components
all_RMSE_glmm_FEMAact_covar_FID    = cellfun(@(x) x.RMSE_glmm_FEMAact_covar_FID,    allResults);
all_RMSE_glmm_FEMAcom_covar_FID    = cellfun(@(x) x.RMSE_glmm_FEMAcom_covar_FID,    allResults);
all_RMSE_FEMAact_FEMAcom_covar_FID = cellfun(@(x) x.RMSE_FEMAact_FEMAcom_covar_FID, allResults);

all_RMSE_glmm_FEMAact_covar_IID    = cellfun(@(x) x.RMSE_glmm_FEMAact_covar_IID,    allResults);
all_RMSE_glmm_FEMAcom_covar_IID    = cellfun(@(x) x.RMSE_glmm_FEMAcom_covar_IID,    allResults);
all_RMSE_FEMAact_FEMAcom_covar_IID = cellfun(@(x) x.RMSE_FEMAact_FEMAcom_covar_IID, allResults);

% Variance-covariance matrix
all_RMSE_glmm_FEMAact_sig2_FID    = cellfun(@(x) x.RMSE_glmm_FEMAact_sig2_FID,    allResults);
all_RMSE_glmm_FEMAact_sig2_IID    = cellfun(@(x) x.RMSE_glmm_FEMAact_sig2_IID,    allResults);

all_RMSE_glmm_FEMAcom_sig2_FID    = cellfun(@(x) x.RMSE_glmm_FEMAcom_sig2_FID,    allResults);
all_RMSE_glmm_FEMAcom_sig2_IID    = cellfun(@(x) x.RMSE_glmm_FEMAcom_sig2_IID,    allResults);

all_RMSE_FEMAact_FEMAcom_sig2_FID = cellfun(@(x) x.RMSE_FEMAact_FEMAcom_sig2_FID, allResults);
all_RMSE_FEMAact_FEMAcom_sig2_IID = cellfun(@(x) x.RMSE_FEMAact_FEMAcom_sig2_IID, allResults);

all_RMSE_true_FEMAact_sig2_FID    = cellfun(@(x) x.RMSE_true_FEMAact_sig2_FID,    allResults);
all_RMSE_true_FEMAact_sig2_IID    = cellfun(@(x) x.RMSE_true_FEMAact_sig2_IID,    allResults);

all_RMSE_true_FEMAcom_sig2_FID    = cellfun(@(x) x.RMSE_true_FEMAcom_sig2_FID,    allResults);
all_RMSE_true_FEMAcom_sig2_IID    = cellfun(@(x) x.RMSE_true_FEMAcom_sig2_IID,    allResults);

all_RMSE_true_glmm_sig2_FID       = cellfun(@(x) x.RMSE_true_glmm_sig2_FID,       allResults);
all_RMSE_true_glmm_sig2_IID       = cellfun(@(x) x.RMSE_true_glmm_sig2_IID,       allResults);

%% Experimental detail
all_var_RFX = cellfun(@(x) str2double(x.ExpName(regexpi(x.ExpName, 'varRFX', 'end')+2:regexpi(x.ExpName, 'varRFX', 'end')+5)), allResults);
all_var_Sub = cellfun(@(x) str2double(x.ExpName(regexpi(x.ExpName, 'varSub', 'end')+2:regexpi(x.ExpName, 'varSub', 'end')+5)), allResults);
all_var_Fam = cellfun(@(x) str2double(x.ExpName(regexpi(x.ExpName, 'varFam', 'end')+2:regexpi(x.ExpName, 'varFam', 'end')+5)), allResults);
all_var_FFX = cellfun(@(x) str2double(x.ExpName(regexpi(x.ExpName, 'varFFX', 'end')+2:regexpi(x.ExpName, 'varFFX', 'end')+5)), allResults);
all_var_eps = cellfun(@(x) str2double(x.ExpName(regexpi(x.ExpName, 'varEPS', 'end')+2:regexpi(x.ExpName, 'varEPS', 'end')+5)), allResults);

%% Concatenate ground truth as (15*50)*84
numCoeff                = length(allResults{1,1}.groundTruth.mod_FFX);
all_gTruth_beta         = zeros(numCoeff, 50, length(listExp));
all_gTruth_variance_F   = zeros(length(locDiag), 50, length(listExp));
all_gTruth_variance_S   = zeros(length(locDiag), 50, length(listExp));
all_gTruth_covar_F      = zeros(length(locOffDiag), 50, length(listExp));
all_gTruth_covar_S      = zeros(length(locOffDiag), 50, length(listExp));
all_gTruth_Varcovar_F   = zeros(25, 50, length(listExp));
all_gTruth_Varcovar_S   = zeros(25, 50, length(listExp));

temp_betaCoeff  = cellfun(@(x) x.groundTruth.mod_FFX, allResults, 'UniformOutput', false);
temp_variance_F = cellfun(@(x) x.groundTruth.varCovarMatrix_family(locDiag), allResults, 'UniformOutput', false);
temp_variance_S = cellfun(@(x) x.groundTruth.varCovarMatrix_subj(locDiag),   allResults, 'UniformOutput', false);
temp_covar_F    = cellfun(@(x) x.groundTruth.varCovarMatrix_family(locOffDiag), allResults, 'UniformOutput', false);
temp_covar_S    = cellfun(@(x) x.groundTruth.varCovarMatrix_subj(locOffDiag),   allResults, 'UniformOutput', false);
temp_Varcovar_F = cellfun(@(x) x.groundTruth.varCovarMatrix_family(:), allResults, 'UniformOutput', false);
temp_Varcovar_S = cellfun(@(x) x.groundTruth.varCovarMatrix_subj(:),   allResults, 'UniformOutput', false);

for ii = 1:length(listExp)
    all_gTruth_beta(:,:,ii)         = [temp_betaCoeff{ii,:}];
    all_gTruth_variance_F(:,:,ii)   = [temp_variance_F{ii,:}];
    all_gTruth_variance_S(:,:,ii)   = [temp_variance_S{ii,:}];
    all_gTruth_covar_F(:,:,ii)      = [temp_covar_F{ii,:}];
    all_gTruth_covar_S(:,:,ii)      = [temp_covar_S{ii,:}];
    all_gTruth_Varcovar_F(:,:,ii)   = [temp_Varcovar_F{ii,:}];
    all_gTruth_Varcovar_S(:,:,ii)   = [temp_Varcovar_S{ii,:}];
end
clear temp*

%% Concatenate FEMA actual results as (xx * 50) * 84
all_FEMAact_beta         = zeros(numCoeff, 50, length(listExp));
all_FEMAact_variance_F   = zeros(length(locDiag), 50, length(listExp));
all_FEMAact_variance_S   = zeros(length(locDiag), 50, length(listExp));
all_FEMAact_covar_F      = zeros(length(locOffDiag), 50, length(listExp));
all_FEMAact_covar_S      = zeros(length(locOffDiag), 50, length(listExp));
all_FEMAact_Varcovar_F   = zeros(25, 50, length(listExp));
all_FEMAact_Varcovar_S   = zeros(25, 50, length(listExp));

temp_betaCoeff  = cellfun(@(x) x.res_FEMA_act.beta_hat, allResults, 'UniformOutput', false);
temp_variance_F = cellfun(@(x) x.res_FEMA_act.sig2use_FID(locDiag), allResults, 'UniformOutput', false);
temp_variance_S = cellfun(@(x) x.res_FEMA_act.sig2use_IID(locDiag),   allResults, 'UniformOutput', false);
temp_covar_F    = cellfun(@(x) x.res_FEMA_act.sig2use_FID(locOffDiag), allResults, 'UniformOutput', false);
temp_covar_S    = cellfun(@(x) x.res_FEMA_act.sig2use_IID(locOffDiag),   allResults, 'UniformOutput', false);
temp_Varcovar_F = cellfun(@(x) x.res_FEMA_act.sig2use_FID(:), allResults, 'UniformOutput', false);
temp_Varcovar_S = cellfun(@(x) x.res_FEMA_act.sig2use_IID(:),   allResults, 'UniformOutput', false);

for ii = 1:length(listExp)
    all_FEMAact_beta(:,:,ii)         = [temp_betaCoeff{ii,:}];
    all_FEMAact_variance_F(:,:,ii)   = [temp_variance_F{ii,:}];
    all_FEMAact_variance_S(:,:,ii)   = [temp_variance_S{ii,:}];
    all_FEMAact_covar_F(:,:,ii)      = [temp_covar_F{ii,:}];
    all_FEMAact_covar_S(:,:,ii)      = [temp_covar_S{ii,:}];
    all_FEMAact_Varcovar_F(:,:,ii)   = [temp_Varcovar_F{ii,:}];
    all_FEMAact_Varcovar_S(:,:,ii)   = [temp_Varcovar_S{ii,:}];
end
clear temp*

%% Concatenate FEMA compiled results as (xx * 50) * 84
all_FEMAcom_beta         = zeros(numCoeff, 50, length(listExp));
all_FEMAcom_variance_F   = zeros(length(locDiag), 50, length(listExp));
all_FEMAcom_variance_S   = zeros(length(locDiag), 50, length(listExp));
all_FEMAcom_covar_F      = zeros(length(locOffDiag), 50, length(listExp));
all_FEMAcom_covar_S      = zeros(length(locOffDiag), 50, length(listExp));
all_FEMAcom_Varcovar_F   = zeros(25, 50, length(listExp));
all_FEMAcom_Varcovar_S   = zeros(25, 50, length(listExp));

temp_betaCoeff  = cellfun(@(x) x.res_FEMA_com.beta_hat, allResults, 'UniformOutput', false);
temp_variance_F = cellfun(@(x) x.res_FEMA_com.sig2use_FID(locDiag), allResults, 'UniformOutput', false);
temp_variance_S = cellfun(@(x) x.res_FEMA_com.sig2use_IID(locDiag),   allResults, 'UniformOutput', false);
temp_covar_F    = cellfun(@(x) x.res_FEMA_com.sig2use_FID(locOffDiag), allResults, 'UniformOutput', false);
temp_covar_S    = cellfun(@(x) x.res_FEMA_com.sig2use_IID(locOffDiag),   allResults, 'UniformOutput', false);
temp_Varcovar_F = cellfun(@(x) x.res_FEMA_com.sig2use_FID(:), allResults, 'UniformOutput', false);
temp_Varcovar_S = cellfun(@(x) x.res_FEMA_com.sig2use_IID(:),   allResults, 'UniformOutput', false);

for ii = 1:length(listExp)
    all_FEMAcom_beta(:,:,ii)         = [temp_betaCoeff{ii,:}];
    all_FEMAcom_variance_F(:,:,ii)   = [temp_variance_F{ii,:}];
    all_FEMAcom_variance_S(:,:,ii)   = [temp_variance_S{ii,:}];
    all_FEMAcom_covar_F(:,:,ii)      = [temp_covar_F{ii,:}];
    all_FEMAcom_covar_S(:,:,ii)      = [temp_covar_S{ii,:}];
    all_FEMAcom_Varcovar_F(:,:,ii)   = [temp_Varcovar_F{ii,:}];
    all_FEMAcom_Varcovar_S(:,:,ii)   = [temp_Varcovar_S{ii,:}];
end
clear temp*

%% Concatenate glmm results as (xx * 50) * 84
all_glmm_beta         = zeros(numCoeff, 50, length(listExp));
all_glmm_variance_F   = zeros(length(locDiag), 50, length(listExp));
all_glmm_variance_S   = zeros(length(locDiag), 50, length(listExp));
all_glmm_covar_F      = zeros(length(locOffDiag), 50, length(listExp));
all_glmm_covar_S      = zeros(length(locOffDiag), 50, length(listExp));
all_glmm_Varcovar_F   = zeros(25, 50, length(listExp));
all_glmm_Varcovar_S   = zeros(25, 50, length(listExp));

temp_betaCoeff  = cellfun(@(x) x.res_glmm_coeff.Estimate, allResults, 'UniformOutput', false);
temp_variance_F = cellfun(@(x) x.res_glmm_varCovar_FID(locDiag), allResults, 'UniformOutput', false);
temp_variance_S = cellfun(@(x) x.res_glmm_varCovar_IID(locDiag),   allResults, 'UniformOutput', false);
temp_covar_F    = cellfun(@(x) x.res_glmm_varCovar_FID(locOffDiag), allResults, 'UniformOutput', false);
temp_covar_S    = cellfun(@(x) x.res_glmm_varCovar_IID(locOffDiag),   allResults, 'UniformOutput', false);
temp_Varcovar_F = cellfun(@(x) x.res_glmm_varCovar_FID(:), allResults, 'UniformOutput', false);
temp_Varcovar_S = cellfun(@(x) x.res_glmm_varCovar_IID(:),   allResults, 'UniformOutput', false);

for ii = 1:length(listExp)
    all_glmm_beta(:,:,ii)         = [temp_betaCoeff{ii,:}];
    all_glmm_variance_F(:,:,ii)   = [temp_variance_F{ii,:}];
    all_glmm_variance_S(:,:,ii)   = [temp_variance_S{ii,:}];
    all_glmm_covar_F(:,:,ii)      = [temp_covar_F{ii,:}];
    all_glmm_covar_S(:,:,ii)      = [temp_covar_S{ii,:}];
    all_glmm_Varcovar_F(:,:,ii)   = [temp_Varcovar_F{ii,:}];
    all_glmm_Varcovar_S(:,:,ii)   = [temp_Varcovar_S{ii,:}];
end

%% Save results
save(fullfile(saveLoc, 'summary_exp002.mat'));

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
