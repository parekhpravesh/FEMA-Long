addpath /Applications/Toolboxes/tight_subplot
workDir = '/Applications/Projects/2025-01-28_FEMA-unstructured/2025-09-04_results';
load(fullfile(workDir, 'summary_exp005_randCov_same_FSE.mat'));
outDir  = '/Users/praveshp/Library/CloudStorage/OneDrive-UniversitetetiOslo/Papers/2024-05-22_FEMA-GWAS/2025-09-04_Figures';

%% Settings
uqObservations = unique(all_nObs);
uqYVars        = unique(all_nyVars);
uqYVars        = uqYVars(5:end);
yLimit_par     = ceil(max(median(timer_FEMA_parallel,2), [], 'all'));
yLimit_ser     = ceil(max(median(timer_FEMA_serial,2), [], 'all'));

%% Extrapolated timing for glmmTMB
median_glmmTMB_default = median(results_glmmTMB_default{:,2:6},2);
toScale                = round(logspace(0,4,10));
scaled_glmmTMB_default = median_glmmTMB_default .* toScale;

median_glmmTMB_control = median(results_glmmTMB_ctrl{:,2:6},2);
toScale                = round(logspace(0,4,10));
scaled_glmmTMB_control = median_glmmTMB_control .* toScale;

yLimit_glmm_control    = ceil(max(median_glmmTMB_default, [], 'all'));

%% Restructured timming for FEMA
median_FEMA_serial = median(timer_FEMA_serial,2);
median_FEMA_serial = reshape(median_FEMA_serial, 10, 10);

median_FEMA_parallel = median(timer_FEMA_parallel,2);
median_FEMA_parallel = reshape(median_FEMA_parallel, 10, 10);

%% Make labels
legLabel = cell(length(uqYVars),1);
for ii = 1:length(uqYVars)
    legLabel{ii} = addComma(uqYVars(ii));
end

obsLabel = cell(length(uqObservations),1);
for ii = 1:length(uqObservations)
    obsLabel{ii} = addComma(uqObservations(ii));
end

%% Colour scheme: 8-class Dark 2
% colScheme = [27,158,119; 217,95,2; 117,112,179; 231,41,138; 102,166,30; 230,171,2; 166,118,29]./255;
colScheme1 = [27,158,119; 217,95,2]./255;
colScheme  = [117,112,179; 231,41,138; 102,166,30; 230,171,2; 166,118,29; 102,102,102]./255;

%% Initialize figure
fig     = figure('Units', 'centimeters', 'Position', [10 10 18 12]);
allH    = tight_subplot(1, 3, [0.00 0.1], [0.3 0.05], [0.085 0.02]);
hold(allH(:), 'on');

% Plot comparison with glmmTMB
locs = all_nyVars == 1;
l1 = plot(allH(1), all_nObs(locs), median(timer_FEMA_serial(locs,:),2), ...
         'Marker', '.', 'MarkerEdgeColor', 'k', 'MarkerSize', 8, 'Color', colScheme1(1,:), 'LineStyle', '-', 'LineWidth', 1.5);

l2 = plot(allH(1), all_nObs(locs), median_glmmTMB_default, ...
         'Marker', '.', 'MarkerEdgeColor', 'k', 'MarkerSize', 8, 'Color', colScheme1(2,:), 'LineStyle', '-', 'LineWidth', 1.5);

% Couple of dummy objects
d1 = plot(allH(1), NaN, NaN, 'LineStyle', 'none');
d2 = plot(allH(1), NaN, NaN, 'LineStyle', 'none');

% Modify axes
allH(1).YLim                = [0.1 yLimit_glmm_control];
allH(1).XLim                = [900 max(uqObservations)];
allH(1).XScale              = 'log';
allH(1).YScale              = 'log';
allH(1).YTick               = [0.1, 0.25, 0.5, 1, 2.5, 5, 10, 25, 50, 100, 250, 500, yLimit_glmm_control];
allH(1).XTick               = uqObservations;
allH(1).XTickLabels         = obsLabel; % num2str(uqObservations);
allH(1).XTickLabelRotation  = 90;
allH(1).XAxis.MinorTick     = 'off';
allH(1).YGrid               = 'on';
allH(1).YMinorGrid          = 'off';
allH(1).XAxis.TickLength    = [0.01 0.01];
allH(1).GridAlpha           = 0.05;
allH(1).YAxis.TickLabelMode = 'auto';
allH(1).YLabel.String       = '\bfTime elapsed (s)';
allH(1).XLabel.String       = '\bfNumber of observations';
allH(1).XAxis.FontSize      = 10;
allH(1).YAxis.FontSize      = 10;
allH(1).YLabel.FontSize     = 10;
allH(1).XLabel.FontSize     = 10;

% Plot serial results
for yy = 1:length(uqYVars)
    locs = all_nyVars == uqYVars(yy);
    plot(allH(2), all_nObs(locs), median(timer_FEMA_serial(locs,:),2), ...
         'Marker', '.', 'MarkerEdgeColor', 'k', 'MarkerSize', 8, 'Color', colScheme(yy,:), 'LineStyle', '-', 'LineWidth', 1.5);
end

% Modify axes
allH(2).YLim                = [0.1 yLimit_ser];
allH(2).XLim                = [900 max(uqObservations)];
allH(2).XScale              = 'log';
allH(2).YScale              = 'log';
allH(2).YTick               = [0.1, 0.25, 0.5, 1, 2.5, 5, 10, 25, 50, 100, 250, 500, ...
                               1000, yLimit_ser];
allH(2).XTick               = uqObservations;
allH(2).XTickLabels         = obsLabel; % num2str(uqObservations);
allH(2).XTickLabelRotation  = 90;
allH(2).XAxis.MinorTick     = 'off';
allH(2).YGrid               = 'on';
allH(2).YMinorGrid          = 'off';
allH(2).XAxis.TickLength    = [0.01 0.01];
allH(2).GridAlpha           = 0.05;
allH(2).YAxis.TickLabelMode = 'auto';
allH(2).YLabel.String       = '\bfTime elapsed (s)';
allH(2).XLabel.String       = '\bfNumber of observations';
allH(2).XAxis.FontSize      = 10;
allH(2).YAxis.FontSize      = 10;
allH(2).YLabel.FontSize     = 10;
allH(2).XLabel.FontSize     = 10;

% Plot parallel computing
for yy = 1:length(uqYVars)
    locs = all_nyVars == uqYVars(yy);
    ll(yy) = plot(allH(3), all_nObs(locs), median(timer_FEMA_parallel(locs,:),2), ...
                 'Marker', '.', 'MarkerEdgeColor', 'k', 'MarkerSize', 8, 'Color', colScheme(yy,:), 'LineStyle', '-', 'LineWidth', 1.5);
end

% Modify axes
allH(3).YLim                = [0.1 yLimit_par];
allH(3).XLim                = [900 max(uqObservations)];
allH(3).XScale              = 'log';
allH(3).YScale              = 'log';
allH(3).YTick               = sort([0.1, 0.25, 0.5, 1, 2.5, 5, 10, 25, 50, 100, yLimit_par]);
allH(3).XTick               = uqObservations;
allH(3).XTickLabels         = obsLabel; % num2str(uqObservations);
allH(3).XTickLabelRotation  = 90;
allH(3).XAxis.MinorTick     = 'off';
allH(3).YGrid               = 'on';
allH(3).YMinorGrid          = 'off';
allH(3).XAxis.TickLength    = [0.01 0.01];
allH(3).GridAlpha           = 0.05;
allH(3).YAxis.TickLabelMode = 'auto';
allH(3).YLabel.String       = '\bfTime elapsed (s)';
allH(3).XLabel.String       = '\bfNumber of observations';
allH(3).XAxis.FontSize      = 10;
allH(3).YAxis.FontSize      = 10;
allH(3).YLabel.FontSize     = 10;
allH(3).XLabel.FontSize     = 10;

title(allH(1), 'FEMA vs. glmmTMB', 'FontSize', 11);
title(allH(2), 'FEMA: Serial computing', 'FontSize', 11);
title(allH(3), 'FEMA: Parallel computing', 'FontSize', 11);

% Legend for panel 1
leg1 = legend(allH(1), [l1, l2, d1, d2], {'FEMA', 'glmmTMB', '', ''}, 'Box', 'off', ...
             'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 10, 'NumColumns', 2);
leg1.Position(1) = allH(1).Position(1) - 0.05;
leg1.Position(2) = leg1.Position(2) - 0.28;
title(leg1, 'Single outcome variable', 'FontSize', 10);


% Common legend for 2 and 3
leg = legend(allH(2), ll, legLabel, 'Box', 'off', 'Location', 'southoutside', ...
             'Orientation', 'horizontal', 'NumColumns', 3, 'FontSize', 10);
leg.Position(1) = allH(2).Position(1) + 0.05;
leg.Position(2) = leg.Position(2) - 0.28;
leg.Position(3) = allH(2).Position(3)*2 + 0.1;
title(leg, 'Number of outcome variables', 'FontSize', 10);

% Add the markers a), b), and c)
text(allH(1), allH(1).YAxis.Label.Position(1), allH(1).Title.Position(2), ...
     'a)', 'Units', allH(1).Title.Units, 'VerticalAlignment', 'bottom',   ...
     'HorizontalAlignment', 'right', 'FontSize', allH(1).Title.FontSize, 'FontWeight', 'bold');

text(allH(2), allH(2).YAxis.Label.Position(1), allH(2).Title.Position(2), ...
     'b)', 'Units', allH(2).Title.Units, 'VerticalAlignment', 'bottom',   ...
     'HorizontalAlignment', 'right', 'FontSize', allH(2).Title.FontSize, 'FontWeight', 'bold');

text(allH(3), allH(3).YAxis.Label.Position(1), allH(3).Title.Position(2), ...
     'c)', 'Units', allH(3).Title.Units, 'VerticalAlignment', 'bottom',   ...
     'HorizontalAlignment', 'right', 'FontSize', allH(3).Title.FontSize, 'FontWeight', 'bold');

print(fullfile(outDir, 'exp005_timeit.png'), '-dpng', '-r900');
print(fullfile(outDir, 'exp005_timeit.svg'), '-dsvg');
close(fig);

function numOut = addComma(numIn)
% https://www.mathworks.com/matlabcentral/answers/96131-is-there-a-format-in-matlab-to-display-numbers-such-that-commas-are-automatically-inserted-into-the#answer_105484
   import java.text.*
   jf=java.text.DecimalFormat; % comma for thousands, three decimal places
   numOut= char(jf.format(numIn)); % omit "char" if you want a string out
end