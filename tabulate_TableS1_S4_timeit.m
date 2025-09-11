% Compile results for timing
workDir = '/Applications/Projects/2025-01-28_FEMA-unstructured/2025-09-04_results';
load(fullfile(workDir, 'summary_exp005_randCov_same_FSE.mat'));
outDir  = '/Users/praveshp/Library/CloudStorage/OneDrive-UniversitetetiOslo/Papers/2024-05-22_FEMA-GWAS/2025-09-04_Tables';

%% Settings
uqObservations = unique(all_nObs); % unique(all_nObs) - unique(all_nObs, 'stable');
uqYVars        = unique(all_nyVars);

%% First table: time taken for a single outcome
% Doesn't make sense to include parallel computing for a single outcome
locs            = all_nyVars == 1;
results_S1_ny1  = [uqObservations, ...
                   median(results_glmmTMB_default{:,2:6},2), ...
                   median(timer_FEMA_serial(locs,:),2), ...
                   median(results_glmmTMB_default{:,2:6},2) ./ median(timer_FEMA_serial(locs,:),2)];
results_S1_ny1  = cell2table(num2cell(results_S1_ny1), 'VariableNames', ...
                            {'NumObservations', 'Median_glmmTMB_default', 'Median_FEMA_serial', 'SpeedUp_serial'});


%% Second table: time taken for multiple outcome
% 10 unique observations, 10 outcome
results_S2_acrossY = zeros(100,7);
count = 1;
for jj = 1:length(uqYVars)
    for ii = 1:length(uqObservations)
        % Locations
        loc_glmmTMB = results_glmmTMB_default{:,end} == uqObservations(ii);
        loc_FEMA    = all_nObs == uqObservations(ii) & all_nyVars == uqYVars(jj);
        
        results_S2_acrossY(count,1) = uqObservations(ii);
        results_S2_acrossY(count,2) = uqYVars(jj);
        results_S2_acrossY(count,3) = median(results_glmmTMB_default{loc_glmmTMB,2:6},2) * uqYVars(jj);
        results_S2_acrossY(count,4) = median(timer_FEMA_serial(loc_FEMA,:),2);
        results_S2_acrossY(count,5) = median(timer_FEMA_parallel(loc_FEMA,:),2);
        results_S2_acrossY(count,6) = results_S2_acrossY(count,3) ./ results_S2_acrossY(count,4);
        results_S2_acrossY(count,7) = results_S2_acrossY(count,3) ./ results_S2_acrossY(count,5);
        count = count + 1;
    end
end

results_S2_acrossY  = cell2table(num2cell(results_S2_acrossY), 'VariableNames', ...
                            {'NumObservations', 'NumYVars', 'Median_glmmTMB_default', ...
                            'Median_FEMA_serial', 'Median_FEMA_parallel', 'SpeedUp_serial', 'SpeedUp_parallel'});

%% Third table: time taken for a single outcome, non default glmmTMB
% Doesn't make sense to include parallel computing for a single outcome
locs            = all_nyVars == 1;
results_S3_ny1  = [uqObservations, ...
                   median(results_glmmTMB_ctrl{:,2:6},2), ...
                   median(timer_FEMA_serial(locs,:),2), ...
                   median(results_glmmTMB_ctrl{:,2:6},2) ./ median(timer_FEMA_serial(locs,:),2)];
results_S3_ny1  = cell2table(num2cell(results_S3_ny1), 'VariableNames', ...
                            {'NumObservations', 'Median_glmmTMB', 'Median_FEMA_serial', 'SpeedUp_serial'});

%% Fourth table: time taken for multiple outcome, non default glmmTMB
% 10 unique observations, 10 outcome
results_S4_acrossY = zeros(100,7);
count = 1;
for jj = 1:length(uqYVars)
    for ii = 1:length(uqObservations)
        % Locations
        loc_glmmTMB = results_glmmTMB_ctrl{:,end} == uqObservations(ii);
        loc_FEMA    = all_nObs == uqObservations(ii) & all_nyVars == uqYVars(jj);
        
        results_S4_acrossY(count,1) = uqObservations(ii);
        results_S4_acrossY(count,2) = uqYVars(jj);
        results_S4_acrossY(count,3) = median(results_glmmTMB_ctrl{loc_glmmTMB,2:6},2) * uqYVars(jj);
        results_S4_acrossY(count,4) = median(timer_FEMA_serial(loc_FEMA,:),2);
        results_S4_acrossY(count,5) = median(timer_FEMA_parallel(loc_FEMA,:),2);
        results_S4_acrossY(count,6) = results_S4_acrossY(count,3) ./ results_S4_acrossY(count,4);
        results_S4_acrossY(count,7) = results_S4_acrossY(count,3) ./ results_S4_acrossY(count,5);
        count = count + 1;
    end
end

results_S4_acrossY  = cell2table(num2cell(results_S4_acrossY), 'VariableNames', ...
                            {'NumObservations', 'NumYVars', 'Median_glmmTMB', ...
                            'Median_FEMA_serial', 'Median_FEMA_parallel', 'SpeedUp_serial', 'SpeedUp_parallel'});

%% Write tables
writetable(results_S1_ny1, fullfile(outDir, 'Table_timing_S1_ny1.xlsx'));
writetable(results_S2_acrossY, fullfile(outDir, 'Table_timing_S2_acrossY.xlsx'));
writetable(results_S3_ny1, fullfile(outDir, 'Table_timing_S3_ny1_nonDefault.xlsx'));
writetable(results_S4_acrossY, fullfile(outDir, 'Table_timing_S4_acrossY_nonDefault.xlsx'));
save(fullfile(outDir, 'SupplementaryTables_timing.mat'));