%% Summarize experiment 002 - comparison with ground truth and glmmTMB: FSE
addpath /Applications/Toolboxes/tight_subplot

%% Load results
workDir  = '/Applications/Projects/2025-01-28_FEMA-unstructured/2025-09-04_results';
outDir   = '/Users/praveshp/Library/CloudStorage/OneDrive-UniversitetetiOslo/Papers/2024-05-22_FEMA-GWAS/2025-09-04_Figures';
load(fullfile(workDir, 'summary_exp002.mat'));
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

%% Unique values
uqVarFFX = unique(all_var_FFX(:));
uqVarFam = unique(all_var_Fam(:));
uqVarSub = unique(all_var_Sub(:));
uqVarEPS = unique(all_var_eps(:));

%% Settings
markerFaceAlpha = 0.75;
markerEdgeAlpha = 0.3;
marker          = 'o';
markerSize      = 20;
markerEdgeColor = [0 0 0];
climSettings    = [min(uqVarEPS), max(uqVarEPS)];
fontSize_head   = 9;
fontSize_label  = 10;
fontSize_txt    = 8;

% Colormap: 7-class YlGnBu
cData = [255,255,204; 199,233,180; 127,205,187; 65,182,196; 29,145,192; 34,94,168; 12,44,132]./255;
cData = flipud(cData);

% Initialize figure
fig  = figure('Units', 'centimeters', 'Position', [10 10 18 10]);
allH = tight_subplot(1, 3, [0.04 0.08], [0.26 0.04], [0.075 0.015]);

% Fixed effect
globalMax = max(max(all_gTruth_beta(:)), max(all_FEMAact_beta(:)));
globalMax = 0.1 * ceil(globalMax/0.1);
reshapEPS = permute(repmat(all_var_eps, 1, 1, 15), [3, 2, 1]);

scatter(allH(1), all_gTruth_beta(:), all_FEMAact_beta(:), markerSize, 'filled',   ...
                 'CData', reshapEPS(:), 'MarkerFaceAlpha', markerFaceAlpha, ...
                 'MarkerEdgeColor', markerEdgeColor, 'MarkerEdgeAlpha', markerEdgeAlpha, 'Marker', marker);

clim(allH(1), climSettings);
colormap(allH(1), cData);

% Customize axes
allH(1).Box                    = 'off';
allH(1).YLim                   = [-globalMax globalMax];
allH(1).XLim                   = [-globalMax globalMax];
allH(1).YAxis.TickLabelsMode   = 'auto';
allH(1).XAxis.TickLabelsMode   = 'auto';
allH(1).YAxis.Exponent         = 0;
allH(1).XAxis.Exponent         = 0;
allH(1).YAxis.TickValues       = -globalMax:0.3:round(globalMax,3);
allH(1).XAxis.TickValues       = -globalMax:0.3:round(globalMax,3);
allH(1).YAxis.TickLabelFormat  = '%.2f';
allH(1).XAxis.TickLabelFormat  = '%.2f';
allH(1).YAxis.TickLabelRotation  = 0;
allH(1).XAxis.TickLabelRotation  = 0;
allH(1).YAxis.TickLength       = [0.01 0.01];
allH(1).XAxis.TickLength       = [0.01 0.01];
allH(1).YAxis.FontSize         = fontSize_txt;
allH(1).XAxis.FontSize         = fontSize_txt;

% Title
allH(1).Title.String = 'Fixed effects';

% y label
allH(1).YAxis.Label.String      = 'Estimated \beta (FEMA)';
allH(1).YAxis.Label.FontSize    = fontSize_label;
allH(1).YAxis.Label.FontWeight  = 'bold';

% X label
allH(1).XAxis.Label.String      = 'True \beta';
allH(1).XAxis.Label.FontSize    = fontSize_label;
allH(1).XAxis.Label.FontWeight  = 'bold';

% Add the marker a)
text(allH(1), allH(1).YAxis.Label.Position(1), allH(1).Title.Position(2), ...
     'a)', 'Units', allH(1).Title.Units, 'VerticalAlignment', 'bottom',   ...
     'HorizontalAlignment', 'right', 'FontSize', allH(1).Title.FontSize, 'FontWeight', 'bold');

% Draw a regression line
lm = fitlm(all_gTruth_beta(:), all_FEMAact_beta(:));
ll = refline(allH(1), lm.Coefficients.Estimate(2), lm.Coefficients.Estimate(1));
ll.LineWidth = 1.5;
ll.Color     = [217,95,2]./255;

% Add a text with correlation
tx = text(allH(1), allH(1).XLim(1)+0.15, allH(1).YLim(1)+0.025, ...
    ['\it\bf r\rm\bf = ', num2str(corr(all_gTruth_beta(:), all_FEMAact_beta(:)), '%.3f')], ...
    'VerticalAlignment', 'baseline', 'HorizontalAlignment', 'left', 'Color', [217,95,2]./255);
tx.Units = 'normalized';

% Family effect
globalMax = max(max(all_gTruth_Varcovar_F(:)), max(all_FEMAact_Varcovar_F(:)));
globalMax = 0.1 * ceil(globalMax/0.1);
reshapEPS = permute(repmat(all_var_eps, 1, 1, 25), [3, 2, 1]);

scatter(allH(2), all_gTruth_Varcovar_F(:), all_FEMAact_Varcovar_F(:), markerSize, 'filled',   ...
                 'CData', reshapEPS(:), 'MarkerFaceAlpha', markerFaceAlpha, ...
                 'MarkerEdgeColor', markerEdgeColor, 'MarkerEdgeAlpha', markerEdgeAlpha, 'Marker', marker);

clim(allH(2), climSettings);
colormap(allH(2), cData);

% Customize axes
allH(2).Box                    = 'off';
allH(2).YLim                   = [-globalMax globalMax];
allH(2).XLim                   = [-globalMax globalMax];
allH(2).YAxis.TickLabelsMode   = 'auto';
allH(2).XAxis.TickLabelsMode   = 'auto';
allH(2).YAxis.Exponent         = 0;
allH(2).XAxis.Exponent         = 0;
allH(2).YAxis.TickValues       = -globalMax:0.8:round(globalMax,3);
allH(2).XAxis.TickValues       = -globalMax:0.8:round(globalMax,3);
allH(2).YAxis.TickLabelFormat  = '%.2f';
allH(2).XAxis.TickLabelFormat  = '%.2f';
allH(2).YAxis.TickLabelRotation  = 0;
allH(2).XAxis.TickLabelRotation  = 0;
allH(2).YAxis.TickLength       = [0.01 0.01];
allH(2).XAxis.TickLength       = [0.01 0.01];
allH(2).YAxis.FontSize         = fontSize_txt;
allH(2).XAxis.FontSize         = fontSize_txt;

% TItle
allH(2).Title.String = 'Family effect';

% y label
allH(2).YAxis.Label.String      = 'Estimated var-covar (FEMA)';
allH(2).YAxis.Label.FontSize    = fontSize_label;
allH(2).YAxis.Label.FontWeight  = 'bold';

% X label
allH(2).XAxis.Label.String      = 'True var-covar';
allH(2).XAxis.Label.FontSize    = fontSize_label;
allH(2).XAxis.Label.FontWeight  = 'bold';

% Add the marker b)
text(allH(2), allH(2).YAxis.Label.Position(1), allH(2).Title.Position(2),        ...
              'b)', 'Units', allH(2).Title.Units, 'VerticalAlignment', 'bottom', ...
              'HorizontalAlignment', 'right', 'FontSize', allH(2).Title.FontSize, 'FontWeight', 'bold');

% Draw a regression line
lm = fitlm(all_gTruth_Varcovar_F(:), all_FEMAact_Varcovar_F(:));
ll = refline(allH(2), lm.Coefficients.Estimate(2), lm.Coefficients.Estimate(1));
ll.LineWidth = 1.5;
ll.Color     = [217,95,2]./255;

% Add a text with correlation
% text(allH(2), allH(2).XLim(1)+0.15, allH(2).YLim(1)+0.025, ...
text(allH(2), tx.Position(1), tx.Position(2), ...
    ['\it\bf r\rm\bf = ', num2str(corr(all_gTruth_Varcovar_F(:), all_FEMAact_Varcovar_F(:)), '%.3f')], ...
    'VerticalAlignment', 'baseline', 'HorizontalAlignment', 'left', 'Color', [217,95,2]./255, 'Units', 'normalized');

% Subject effect
globalMax = max(max(all_gTruth_Varcovar_S(:)), max(all_FEMAact_Varcovar_S(:)));
globalMax = 0.1 * ceil(globalMax/0.1);
reshapEPS = permute(repmat(all_var_eps, 1, 1, 25), [3, 2, 1]);

scatter(allH(3), all_gTruth_Varcovar_S(:), all_FEMAact_Varcovar_S(:), markerSize, 'filled',   ...
                 'CData', reshapEPS(:), 'MarkerFaceAlpha', markerFaceAlpha, ...
                 'MarkerEdgeColor', markerEdgeColor, 'MarkerEdgeAlpha', markerEdgeAlpha, 'Marker', marker);

clim(allH(3), climSettings);
colormap(allH(3), cData);

% Customize axes
allH(3).Box                    = 'off';
allH(3).YLim                   = [-globalMax globalMax];
allH(3).XLim                   = [-globalMax globalMax];
allH(3).YAxis.TickLabelsMode   = 'auto';
allH(3).XAxis.TickLabelsMode   = 'auto';
allH(3).YAxis.Exponent         = 0;
allH(3).XAxis.Exponent         = 0;
allH(3).YAxis.TickValues       = linspace(-1.9,1.9,5); % -globalMax:0.8:round(globalMax,3);
allH(3).XAxis.TickValues       = linspace(-1.9,1.9,5); % -globalMax:0.8:round(globalMax,3);
allH(3).YAxis.TickLabelFormat  = '%.2f';
allH(3).XAxis.TickLabelFormat  = '%.2f';
allH(3).YAxis.TickLabelRotation  = 0;
allH(3).XAxis.TickLabelRotation  = 0;
allH(3).YAxis.TickLength       = [0.01 0.01];
allH(3).XAxis.TickLength       = [0.01 0.01];
allH(3).YAxis.FontSize         = fontSize_txt;
allH(3).XAxis.FontSize         = fontSize_txt;

% TItle
allH(3).Title.String = 'Subject effect';

% y label
allH(3).YAxis.Label.String      = 'Estimated var-covar (FEMA)';
allH(3).YAxis.Label.FontSize    = fontSize_label;
allH(3).YAxis.Label.FontWeight  = 'bold';

% X label
allH(3).XAxis.Label.String      = 'True var-covar';
allH(3).XAxis.Label.FontSize    = fontSize_label;
allH(3).XAxis.Label.FontWeight  = 'bold';

% Add the marker c)
text(allH(3), allH(3).YAxis.Label.Position(1), allH(3).Title.Position(2),        ...
              'c)', 'Units', allH(3).Title.Units, 'VerticalAlignment', 'bottom', ...
              'HorizontalAlignment', 'right', 'FontSize', allH(3).Title.FontSize, 'FontWeight', 'bold');

% Draw a regression line
lm = fitlm(all_gTruth_Varcovar_S(:), all_FEMAact_Varcovar_S(:));
ll = refline(allH(3), lm.Coefficients.Estimate(2), lm.Coefficients.Estimate(1));
ll.LineWidth = 1.5;
ll.Color     = [217,95,2]./255;

text(allH(3), tx.Position(1), tx.Position(2), ...
    ['\it\bf r\rm\bf = ', num2str(corr(all_gTruth_Varcovar_S(:), all_FEMAact_Varcovar_S(:)), '%.3f')], ...
    'VerticalAlignment', 'baseline', 'HorizontalAlignment', 'left', 'Color', [217,95,2]./255, 'Units', 'normalized');


% Common colorbar
cb                   = colorbar(allH(1), 'southoutside');
cb.Position(1)       = allH(1).Position(1);
cb.Position(2)       = allH(1).Position(2) - 0.4;
cb.Position(3)       = allH(1).Position(3) * 3 + 0.08 * 2;
cb.Label.String      = 'Proportion of noise';
cb.Label.Rotation    = 0;
cb.FontSize          = fontSize_label;
cb.Label.FontWeight  = 'bold';
cb.Box               = 'off';

% Make sure ticks are in the center
% https://www.mathworks.com/matlabcentral/answers/102056
numcolors       = 7;
cb.Ticks        = (1+0.5*(numcolors-1)/numcolors:(numcolors-1)/numcolors:numcolors) * 0.1;
cb.TickLabels   = 0.1:0.1:0.7;
cb.TickLength   = 0;

print(fullfile(outDir, 'exp002_FEMAact_Corr-All.png'), '-dpng', '-r900');
% print(fullfile(outDir, 'exp002_FEMAact_Corr-All.pdf'), '-dpdf', '-vector');
close(fig);