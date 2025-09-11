dirWork = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/exp004_randCov_same_FSE_nosAge_null';
saveLoc = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/summary';

if not(exist(saveLoc, 'dir'))
    mkdir(saveLoc);
end

listExp    = dir(fullfile(dirWork, '0*'));
numRepeats = 1000;
nXvars     = 100;
nyVars     = 10;

p_act_unstructured  = zeros(length(listExp), numRepeats, nXvars, nyVars, 'single');
p_act_compound      = zeros(length(listExp), numRepeats, nXvars, nyVars, 'single');
p_com_unstructured  = zeros(length(listExp), numRepeats, nXvars, nyVars, 'single');
p_com_compound      = zeros(length(listExp), numRepeats, nXvars, nyVars, 'single');
expNames            = cell(length(listExp), 1);

%% Compile
pool = parpool(50);
for idx = 1:length(listExp)
    listReps = dir(fullfile(dirWork, listExp(idx).name, 'rep*_file_X.mat'));
    tmpName = listExp(idx).name;
    expNames{idx, 1} = tmpName;
    
    parfor reps = 1:length(listReps)
        try
            % Load results
            basename = strrep(listReps(reps).name, '_file_X.mat', '');
            res_actual = load(fullfile(dirWork, tmpName, ['FEMA_actual-', basename, '.mat']), 'logpmat_us', 'logpmat_cs');
            res_com_us = load(fullfile(dirWork, tmpName, ['FEMA_compiled-us-', basename, '_estimates.mat']), 'logpmat');
            res_com_cs = load(fullfile(dirWork, tmpName, ['FEMA_compiled-cs-', basename, '_estimates.mat']), 'logpmat');
    
            % Assign
            p_act_unstructured(idx,reps,:,:) = 10.^-abs(res_actual.logpmat_us);
            p_act_compound(idx,reps,:,:)     = 10.^-abs(res_actual.logpmat_cs);
            p_com_unstructured(idx,reps,:,:) = 10.^-abs(res_com_us.logpmat);
            p_com_compound(idx,reps,:,:)     = 10.^-abs(res_com_cs.logpmat);
        catch
            warning(['Could not process: ', tmpName, ', ', listReps(reps).name]);
        end
    end
end

delete(pool);
clear listReps

%% False positive rates overall:
% Sum over 10 y variables, 100 X varialbes = 1000 values, averaged
% across 1000 repeats, across four threshold values
thresh_p = [0.05, 0.01, 0.001];
res_act_FP_un = zeros(36,length(thresh_p));
res_act_FP_cs = zeros(36,length(thresh_p));
res_com_FP_un = zeros(36,length(thresh_p));
res_com_FP_cs = zeros(36,length(thresh_p));

dist_act_FP_un = zeros(36,1000,length(thresh_p));
dist_act_FP_cs = zeros(36,1000,length(thresh_p));

dist_com_FP_un = zeros(36,1000,length(thresh_p));
dist_com_FP_cs = zeros(36,1000,length(thresh_p));

for thresh = 1:length(thresh_p)
    % Sum over 10 y variables, 100 X varialbes = 1000 values, averaged
    % across 1000 repeats
    res_act_FP_un(:,thresh) = round(mean(sum(sum(p_act_unstructured < thresh_p(thresh),4),3),2));
    res_act_FP_cs(:,thresh) = round(mean(sum(sum(p_act_compound < thresh_p(thresh),4),3),2));

    res_com_FP_un(:,thresh) = round(mean(sum(sum(p_com_unstructured < thresh_p(thresh),4),3),2));
    res_com_FP_cs(:,thresh) = round(mean(sum(sum(p_com_compound < thresh_p(thresh),4),3),2));
    
    dist_act_FP_un(:,:,thresh) = round((sum(sum(p_act_unstructured < thresh_p(thresh),4),3)));
    dist_act_FP_cs(:,:,thresh) = round((sum(sum(p_act_compound < thresh_p(thresh),4),3)));

    dist_com_FP_un(:,:,thresh) = round((sum(sum(p_com_unstructured < thresh_p(thresh),4),3)));
    dist_com_FP_cs(:,:,thresh) = round((sum(sum(p_com_compound < thresh_p(thresh),4),3)));    
end

% fp_act_unstructured = sum(squeeze(sum(p_act_unstructured < 0.05,3)),3);
% fp_act_compound     = sum(squeeze(sum(p_act_compound     < 0.05,3)),3);
% 
% fp_com_unstructured = sum(squeeze(sum(p_com_unstructured < 0.05,3)),3);
% fp_com_compound     = sum(squeeze(sum(p_com_compound     < 0.05,3)),3);
% 
% %% Overall mean across repeats
% mean_fp_act_unstructured = round(mean(fp_act_unstructured,2));
% mean_fp_act_compound     = round(mean(fp_act_compound,2));
% 
% mean_fp_com_unstructured = round(mean(fp_com_unstructured,2));
% mean_fp_com_compound     = round(mean(fp_com_compound,2));

%% Experimental detail
all_var_RFX = cellfun(@(x) str2double(x(regexpi(x, 'varRFX', 'end')+2:regexpi(x, 'varRFX', 'end')+5)), expNames(:,1));
all_var_Sub = cellfun(@(x) str2double(x(regexpi(x, 'varSub', 'end')+2:regexpi(x, 'varSub', 'end')+5)), expNames(:,1));
all_var_Fam = cellfun(@(x) str2double(x(regexpi(x, 'varFam', 'end')+2:regexpi(x, 'varFam', 'end')+5)), expNames(:,1));
all_var_eps = cellfun(@(x) str2double(x(regexpi(x, 'varEPS', 'end')+2:regexpi(x, 'varEPS', 'end')+5)), expNames(:,1));

% %% Summary
% res_summary = zeros(length(listExp),6);
% for ii = 1:length(listExp)
%     res_summary(ii,1) = all_var_RFX(ii,1);
%     res_summary(ii,2) = all_var_Fam(ii,1);
%     res_summary(ii,3) = all_var_Sub(ii,1);
%     res_summary(ii,4) = all_var_eps(ii,1);
%     res_summary(ii,5) = mean_fp_act_unstructured(ii);
%     res_summary(ii,6) = mean_fp_act_compound(ii);
%     res_summary(ii,7) = mean_fp_com_unstructured(ii);
%     res_summary(ii,8) = mean_fp_com_compound(ii);    
% end

% %% Convert to table
% res_summary = cell2table(num2cell(res_summary), 'VariableNames',        ...
%                         {'Var_RFX', 'Var_Fam', 'Var_Subj', 'Var_EPS',   ...
%                         'FP_act_unstructured', 'FP_act_compound',       ...
%                         'FP_com_unstructured', 'FP_com_compound'});

% %% False positive for each y variable 
% FP_unstructured_across_y = ceil(squeeze(mean(squeeze(sum(p_act_unstructured < 0.05,3)),2)));
% FP_compound_across_y     = ceil(squeeze(mean(squeeze(sum(p_act_compound < 0.05,3)),2)));
% 
% fp_us_across_y = zeros(length(listExp),50);
% fp_cs_across_y = zeros(length(listExp),50);
% for ii = 1:50
%     fp_us_across_y(:,ii) = ceil(mean(sum(p_act_unstructured(:,:,:,ii)<0.05,3),2));
%     fp_cs_across_y(:,ii) = ceil(mean(sum(p_act_compound(:,:,:,ii)<0.05,3),2));
% end

%% Clear up before saving
clear pool

%% Save everything
save(fullfile(saveLoc, 'summary_exp004_nosAge_null.mat'));