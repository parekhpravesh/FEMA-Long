%% Carbon footprint estimation
% carbon footprint = energy needed * carbon intensity
% 
% Where the energy needed is:
% 
% runtime * (cores power draw * usage + memory power draw) * PUE * multiplicative factor
% https://advanced.onlinelibrary.wiley.com/doi/10.1002/advs.202100707
% %% Settings v3.0
% TDP_per_core      = 12; % model == Any; in watts
% carbon_intensity  = 475; % Region == World (in gCO2e/kWh)
% PUE               = 1.56; % Provider == unknown
% usage             = 1; % full usage
% memory_power_draw = 0.3725; % from the paper
% memory_used       = 320; % GB
% numCores          = 64;
% 
% % Testing
% runtime = 1; % hours
% carbon_footprint = runtime * (numCores * TDP_per_core * usage + memory_used * memory_power_draw) * PUE * carbon_intensity * 0.001;
% 
% 
% runtime = 1/60; % hours
% carbon_footprint = runtime * (numCores * TDP_per_core * usage + memory_used * memory_power_draw) * PUE * carbon_intensity * 0.001;

%% Read timing table
workDir = '/Users/praveshp/Library/CloudStorage/OneDrive-UniversitetetiOslo/Papers/2024-05-22_FEMA-GWAS/2025-09-04_Tables';
load(fullfile(workDir, 'SupplementaryTables_timing.mat'));

%% Calculate carbon footprint
footprint_FEMA_serial   = zeros(100,1);
footprint_FEMA_parallel = zeros(100,1);
footprint_glmm_default  = zeros(100,1);
footprint_glmm_control  = zeros(100,1);

for ii = 1:100
    footprint_FEMA_serial(ii)   = calcFootprint(results_S2_acrossY.Median_FEMA_serial(ii));
    footprint_FEMA_parallel(ii) = calcFootprint(results_S2_acrossY.Median_FEMA_parallel(ii));
    footprint_glmm_default(ii)  = calcFootprint(results_S2_acrossY.Median_glmmTMB_default(ii));
    footprint_glmm_control(ii)  = calcFootprint(results_S4_acrossY.Median_glmmTMB(ii));
end

%% Make into a table
results_S5 = cell2table(num2cell([all_nObs, all_nyVars, footprint_glmm_default,   ...
                                 footprint_FEMA_serial, footprint_FEMA_parallel,  ...
                                 footprint_glmm_default ./ footprint_FEMA_serial, ...
                                 footprint_glmm_default ./ footprint_FEMA_parallel]), ...
                                 'VariableNames', {'NumObservations', 'NumYVars', ...
                                 'Footprint_glmmTMB_default', 'Footprint_FEMA_serial', ...
                                 'Footprint_FEMA_parallel', 'GreenRatio_serial', 'GreenRatio_parallel'});

results_S6 = cell2table(num2cell([all_nObs, all_nyVars, footprint_glmm_control,   ...
                                 footprint_FEMA_serial, footprint_FEMA_parallel,  ...
                                 footprint_glmm_control ./ footprint_FEMA_serial, ...
                                 footprint_glmm_control ./ footprint_FEMA_parallel]), ...
                                 'VariableNames', {'NumObservations', 'NumYVars', ...
                                 'Footprint_glmmTMB_control', 'Footprint_FEMA_serial', ...
                                 'Footprint_FEMA_parallel', 'GreenRatio_serial', 'GreenRatio_parallel'});


%% Write tables
writetable(results_S5, fullfile(outDir, 'Table_carbonFootprint_S5.xlsx'));
writetable(results_S6, fullfile(outDir, 'Table_carbonFootprint_S6.xlsx'));
save(fullfile(outDir, 'SupplementaryTables_carbonFootprint.mat'));


function carbonFootprint = calcFootprint(runtime)
% Units = gCO2e
% Settings v3.0
TDP_per_core      = 12;     % model == Any; in watts
carbon_intensity  = 475;    % Region == World (in gCO2e/kWh)
PUE               = 1.56;   % Provider == unknown
usage             = 1;      % full usage
memory_power_draw = 0.3725; % from the paper
memory_used       = 320;    % GB
numCores          = 64;

% Convert runtime from seconds to hours
runtime = runtime/3600;

carbonFootprint = runtime * (numCores * TDP_per_core * usage  + ...
                             memory_used * memory_power_draw) * ...
                             PUE * carbon_intensity * 0.001;
end