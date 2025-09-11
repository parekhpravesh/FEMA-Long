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

%% Global settings
scalingFactor_ax5 = 2/3;
scalingFactor_ax6 = 1/3; % 1/3 * 2/3 = 2/9
scalingFactor_ax7 = 1/9; % 1/3 * 1/3 = 1/9
numAxes           = 5;
vertGap           = 0.1;
gapBetweenAxes    = 0.01;

% Swarm settings
markerSize      = 15;
MarkerFaceAlpha = 1;
MarkerEdgeAlpha = 1;
MarkerEdgeColor = [0 0 0];
climSettings    = [min(uqVarEPS), max(uqVarEPS)];
fontSize_txt    = 7.5;
fontSize_head   = 9;
fontSize_label  = 10;

% Colormap: 7-class YlGnBu
cData = [255,255,204; 199,233,180; 127,205,187; 65,182,196; 29,145,192; 34,94,168; 12,44,132]./255;
cData = flipud(cData);

% Text colors
col_FFX = [27,158,119]./255;
col_Fam = [217,95,2]./255;
col_Sub = [117,112,179]./255;

%% Swarm: sig2 family true - FEMA
[allH, fig] = initialize(numAxes, vertGap,  scalingFactor_ax5, scalingFactor_ax6, scalingFactor_ax7, gapBetweenAxes);
hold(allH(:), 'on');

globalMax = max(all_RMSE_true_FEMAact_sig2_FID(:));
globalMax = 0.01 * ceil(globalMax/0.01);

for ii = 1:length(uqVarFam)

    % Identify plotting conditions
    locs            = all_var_Fam(:,1) == uqVarFam(ii);
    subset_sig2F    = all_RMSE_true_FEMAact_sig2_FID(locs, :);
    tmp_var_eps     = all_var_eps(locs,:);
    tmp_var_FFX     = all_var_FFX(locs,1);
    tmp_var_subj    = all_var_Sub(locs,1);
    tmp_var_Fam     = all_var_Fam(locs,1);

    % Reshape and swarm chart
    tmp = repmat((1:size(subset_sig2F,1))', 1, 50);
    swarmchart(allH(ii), tmp(:), subset_sig2F(:), markerSize, 'filled', 'CData', tmp_var_eps(:), ...
               'MarkerFaceAlpha', MarkerFaceAlpha, 'MarkerEdgeColor', MarkerEdgeColor, ...
               'MarkerEdgeAlpha', MarkerEdgeAlpha, 'Marker', 'o');

    clim(allH(ii), climSettings);
    colormap(allH(ii), cData);

    % Customize axes
    allH(ii).YLim                   = [0 globalMax];
    allH(ii).XLim                   = [0.25 size(subset_sig2F,1)+0.75];
    allH(ii).YAxis.TickLabelsMode   = 'auto';
    allH(ii).YAxis.Exponent         = 0;
    allH(ii).YAxis.TickValues       = 0:0.04:round(globalMax,3);
    allH(ii).YAxis.TickLabelFormat  = '%.2f';
    allH(ii).XAxis.TickValues       = 1:size(subset_sig2F,1);
    allH(ii).XAxis.TickLength       = [0 0];
    allH(ii).XAxis.TickLabels       = [];
    allH(ii).Box                    = 'off';
    allH(ii).YAxis.FontSize         = fontSize_txt;
    allH(ii).YAxis.TickLength       = [0.01 0.01];

    % Print X axis text
    for jj = 1:size(subset_sig2F,1)        
        % text(allH(ii), jj, -0.045, num2str(tmp_var_FFX(jj),  '%.1f'), 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_FFX, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'baseline');
        % text(allH(ii), jj, -0.075, num2str(tmp_var_subj(jj), '%.1f'), 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Sub, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'baseline');

        text(allH(ii), jj, -0.027, num2str(tmp_var_FFX(jj),  '%.1f'), 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_FFX, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'baseline');
        text(allH(ii), jj, -0.048, num2str(tmp_var_subj(jj), '%.1f'), 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Sub, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'baseline');
    end

    % Print text labels
    if ii == 1
        % t1 = text(allH(ii), -0.55, -0.045, 'V(FFX)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_FFX, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'VerticalAlignment', 'baseline');
        % t2 = text(allH(ii), -0.55, -0.075, 'V(Sub)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Sub, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'VerticalAlignment', 'baseline');

        t1 = text(allH(ii), -0.7, -0.027, 'V(FFX)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_FFX, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'VerticalAlignment', 'baseline');
        t2 = text(allH(ii), -0.7, -0.048, 'V(Sub)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Sub, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'VerticalAlignment', 'baseline');

        % Save position in normalized unit
        t1.Units    = 'normalized';
        t1_position = t1.Position;
        t2.Units    = 'normalized';
        t2_position = t2.Position;
    else
        if ii <= 4
            t1 = text(allH(ii), t1_position(1), t1_position(2), 'V(FFX)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_FFX, 'HorizontalAlignment', 'center', 'Units', 'normalized', 'VerticalAlignment', 'baseline');
            t2 = text(allH(ii), t2_position(1), t2_position(2), 'V(Sub)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Sub, 'HorizontalAlignment', 'center', 'Units', 'normalized', 'VerticalAlignment', 'baseline');
        else
            if ii == 5
                t1 = text(allH(ii), t1_position(1) * 3/2, t1_position(2), 'V(FFX)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_FFX, 'HorizontalAlignment', 'center', 'Units', 'normalized', 'VerticalAlignment', 'baseline');
                t2 = text(allH(ii), t2_position(1) * 3/2, t2_position(2), 'V(Sub)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Sub, 'HorizontalAlignment', 'center', 'Units', 'normalized', 'VerticalAlignment', 'baseline');
            end
        end
    end

    % Remove y labels for axes 6 and 7
    if ii > 5
        allH(ii).YAxis.TickLabel  = [];
    end

    % Add a title
    t = title(allH(ii), ['V(Fam) = ', num2str(uqVarFam(ii), '%.1f')], 'FontSize', fontSize_head, 'Color', col_Fam);
end

% Colormap
cb                   = colorbar(allH(1), 'eastoutside');
cb.Position(1)       = allH(1).Position(1) + allH(1).Position(3) + gapBetweenAxes*2;
cb.Position(2)       = allH(5).Position(2);
cb.Position(4)       = cb.Position(4) * numAxes + (numAxes-1) * vertGap;
% cb.Position(3)       = 0.02;
cb.Label.String      = 'V(noise)';
cb.Label.Rotation    = 0;
cb.Label.Position(1) = (cb.Position(1) + cb.Position(3))/2;
cb.Label.Position(2) = cb.Position(4) - 0.14;
cb.FontSize          = fontSize_txt;
cb.Label.FontWeight  = 'bold';
cb.Box               = 'off';

% Common RMSE label
allH(3).YAxis.Label.String      = 'RMSE: varCovar true - FEMA';
allH(3).YAxis.Label.FontSize    = fontSize_label;
allH(3).YAxis.Label.FontWeight  = 'bold';
allH(3).YAxis.Label.Position(1) = allH(3).YAxis.Label.Position(1) - 0.15;

% Make tick lengths uniform (inverse of axis scaling factor)
allH(5).YAxis.TickLength = [0.01 0.01] * 3/2;
allH(6).YAxis.TickLength = [0.01 0.01] * 9/2;
allH(7).YAxis.TickLength = [0.01 0.01] * 9;

% Make sure ticks are in the center
% https://www.mathworks.com/matlabcentral/answers/102056
numcolors       = 7;
cb.Ticks        = (1+0.5*(numcolors-1)/numcolors:(numcolors-1)/numcolors:numcolors) * 0.1;
cb.TickLabels   = 0.1:0.1:0.7;
cb.TickLength   = 0;

% Export results
print(fullfile(outDir, 'exp002-FSE-sig2F_true-FEMAactual_swarm.png'), '-dpng', '-r900');
print(fullfile(outDir, 'exp002-FSE-sig2F_true-FEMAactual_swarm.svg'), '-dsvg');
close(fig);

%% Swarm: sig2 subject true - FEMA
[allH, fig] = initialize(numAxes, vertGap,  scalingFactor_ax5, scalingFactor_ax6, scalingFactor_ax7, gapBetweenAxes);
hold(allH(:), 'on');

globalMax = max(all_RMSE_true_FEMAact_sig2_IID(:));
globalMax = 0.01 * ceil(globalMax/0.01);

for ii = 1:length(uqVarSub)

    % Identify plotting conditions
    locs            = all_var_Sub(:,1) == uqVarSub(ii);
    subset_sig2S    = all_RMSE_true_FEMAact_sig2_IID(locs, :);
    tmp_var_eps     = all_var_eps(locs,:);
    tmp_var_FFX     = all_var_FFX(locs,1);
    tmp_var_subj    = all_var_Sub(locs,1);
    tmp_var_Fam     = all_var_Fam(locs,1);

    % Reshape and swarm chart
    tmp = repmat((1:size(subset_sig2S,1))', 1, 50);
    swarmchart(allH(ii), tmp(:), subset_sig2S(:), markerSize, 'filled', 'CData', tmp_var_eps(:), ...
               'MarkerFaceAlpha', MarkerFaceAlpha, 'MarkerEdgeColor', MarkerEdgeColor, ...
               'MarkerEdgeAlpha', MarkerEdgeAlpha, 'Marker', 'o');

    clim(allH(ii), climSettings);
    colormap(allH(ii), cData);

    % Customize axes
    allH(ii).YLim                   = [0 globalMax];
    allH(ii).XLim                   = [0.25 size(subset_sig2S,1)+0.75];
    allH(ii).YAxis.TickLabelsMode   = 'auto';
    allH(ii).YAxis.Exponent         = 0;
    allH(ii).YAxis.TickValues       = 0:0.03:round(globalMax,3);
    allH(ii).YAxis.TickLabelFormat  = '%.2f';
    allH(ii).XAxis.TickValues       = 1:size(subset_sig2S,1);
    allH(ii).XAxis.TickLength       = [0 0];
    allH(ii).XAxis.TickLabels       = [];
    allH(ii).Box                    = 'off';
    allH(ii).YAxis.FontSize         = fontSize_txt;
    allH(ii).YAxis.TickLength       = [0.01 0.01];

    % Print X axis text
    for jj = 1:size(subset_sig2S,1)        
        text(allH(ii), jj, -0.018, num2str(tmp_var_FFX(jj), '%.1f'), 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_FFX, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'baseline');
        text(allH(ii), jj, -0.032, num2str(tmp_var_Fam(jj), '%.1f'), 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Fam, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'baseline');
    end

    % Print text labels
    if ii == 1
        t1 = text(allH(ii), -0.7, -0.018, 'V(FFX)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_FFX, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'VerticalAlignment', 'baseline');
        t2 = text(allH(ii), -0.7, -0.032, 'V(Fam)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Fam, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'VerticalAlignment', 'baseline');

        % Save position in normalized unit
        t1.Units    = 'normalized';
        t1_position = t1.Position;
        t2.Units    = 'normalized';
        t2_position = t2.Position;
    else
        if ii <= 4
            t1 = text(allH(ii), t1_position(1), t1_position(2), 'V(FFX)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_FFX, 'HorizontalAlignment', 'center', 'Units', 'normalized', 'VerticalAlignment', 'baseline');
            t2 = text(allH(ii), t2_position(1), t2_position(2), 'V(Fam)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Fam, 'HorizontalAlignment', 'center', 'Units', 'normalized', 'VerticalAlignment', 'baseline');
        else
            if ii == 5
                t1 = text(allH(ii), t1_position(1) * 3/2, t1_position(2), 'V(FFX)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_FFX, 'HorizontalAlignment', 'center', 'Units', 'normalized', 'VerticalAlignment', 'baseline');
                t2 = text(allH(ii), t2_position(1) * 3/2, t2_position(2), 'V(Fam)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Fam, 'HorizontalAlignment', 'center', 'Units', 'normalized', 'VerticalAlignment', 'baseline');
            end
        end
    end

    % Remove y labels for axes 6 and 7
    if ii > 5
        allH(ii).YAxis.TickLabel  = [];
    end

    % Add a title
    t = title(allH(ii), ['V(Sub) = ', num2str(uqVarFam(ii), '%.1f')], 'FontSize', fontSize_head, 'Color', col_Sub);
end

% Colormap
cb                   = colorbar(allH(1), 'eastoutside');
cb.Position(1)       = allH(1).Position(1) + allH(1).Position(3) + gapBetweenAxes*2;
cb.Position(2)       = allH(5).Position(2);
cb.Position(4)       = cb.Position(4) * numAxes + (numAxes-1) * vertGap;
cb.Label.String      = 'V(noise)';
cb.Label.Rotation    = 0;
cb.Label.Position(1) = (cb.Position(1) + cb.Position(3))/2;
cb.Label.Position(2) = cb.Position(4) - 0.14;
cb.FontSize          = fontSize_txt;
cb.Label.FontWeight  = 'bold';
cb.Box               = 'off';

% Common RMSE label
allH(3).YAxis.Label.String      = 'RMSE: varCovar true - FEMA';
allH(3).YAxis.Label.FontSize    = fontSize_label;
allH(3).YAxis.Label.FontWeight  = 'bold';
allH(3).YAxis.Label.Position(1) = allH(3).YAxis.Label.Position(1) - 0.15;

% Make tick lengths uniform (inverse of axis scaling factor)
allH(5).YAxis.TickLength = [0.01 0.01] * 3/2;
allH(6).YAxis.TickLength = [0.01 0.01] * 9/2;
allH(7).YAxis.TickLength = [0.01 0.01] * 9;

% Make sure ticks are in the center
% https://www.mathworks.com/matlabcentral/answers/102056
numcolors       = 7;
cb.Ticks        = (1+0.5*(numcolors-1)/numcolors:(numcolors-1)/numcolors:numcolors) * 0.1;
cb.TickLabels   = 0.1:0.1:0.7;
cb.TickLength   = 0;

% Export results
print(fullfile(outDir, 'exp002-FSE-sig2S_true-FEMAactual_swarm.png'), '-dpng', '-r900');
print(fullfile(outDir, 'exp002-FSE-sig2S_true-FEMAactual_swarm.svg'), '-dsvg');
close(fig);

%% Swarm: beta true - FEMA
[allH, fig] = initialize(numAxes, vertGap,  scalingFactor_ax5, scalingFactor_ax6, scalingFactor_ax7, gapBetweenAxes);
hold(allH(:), 'on');

globalMax = max(all_RMSE_true_FEMAact_beta(:));
globalMax = 0.01 * ceil(globalMax/0.01);

for ii = 1:length(uqVarFam)

    % Identify plotting conditions
    locs            = all_var_FFX(:,1) == uqVarFFX(ii);
    subset_beta     = all_RMSE_true_FEMAact_beta(locs, :);
    tmp_var_eps     = all_var_eps(locs,:);
    tmp_var_FFX     = all_var_FFX(locs,1);
    tmp_var_subj    = all_var_Sub(locs,1);
    tmp_var_Fam     = all_var_Fam(locs,1);

    % Reshape and swarm chart
    tmp = repmat((1:size(subset_beta,1))', 1, 50);
    swarmchart(allH(ii), tmp(:), subset_beta(:), markerSize, 'filled', 'CData', tmp_var_eps(:), ...
               'MarkerFaceAlpha', MarkerFaceAlpha, 'MarkerEdgeColor', MarkerEdgeColor, ...
               'MarkerEdgeAlpha', MarkerEdgeAlpha, 'Marker', 'o');

    clim(allH(ii), climSettings);
    colormap(allH(ii), cData);

    % Customize axes
    allH(ii).YLim                   = [0 globalMax];
    allH(ii).XLim                   = [0.25 size(subset_beta,1)+0.75];
    allH(ii).YAxis.TickLabelsMode   = 'auto';
    allH(ii).YAxis.Exponent         = 0;
    allH(ii).YAxis.TickValues       = 0:0.03:round(globalMax,3);
    allH(ii).YAxis.TickLabelFormat  = '%.2f';
    allH(ii).XAxis.TickValues       = 1:size(subset_beta,1);
    allH(ii).XAxis.TickLength       = [0 0];
    allH(ii).XAxis.TickLabels       = [];
    allH(ii).Box                    = 'off';
    allH(ii).YAxis.FontSize         = fontSize_txt;
    allH(ii).YAxis.TickLength       = [0.01 0.01];

    % Print X axis text
    for jj = 1:size(subset_beta,1)
        text(allH(ii), jj, -0.018, num2str(tmp_var_Fam(jj),  '%.1f'), 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Fam, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'baseline');
        text(allH(ii), jj, -0.032, num2str(tmp_var_subj(jj), '%.1f'), 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Sub, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'baseline');
    end

    % Print text labels
    if ii == 1
        t1 = text(allH(ii), -0.7, -0.018, 'V(Fam)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Fam, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'VerticalAlignment', 'baseline');
        t2 = text(allH(ii), -0.7, -0.032, 'V(Sub)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Sub, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'VerticalAlignment', 'baseline');

        % Save position in normalized unit
        t1.Units    = 'normalized';
        t1_position = t1.Position;
        t2.Units    = 'normalized';
        t2_position = t2.Position;
    else
        if ii <= 4
            t1 = text(allH(ii), t1_position(1), t1_position(2), 'V(Fam)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Fam, 'HorizontalAlignment', 'center', 'Units', 'normalized', 'VerticalAlignment', 'baseline');
            t2 = text(allH(ii), t2_position(1), t2_position(2), 'V(Sub)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Sub, 'HorizontalAlignment', 'center', 'Units', 'normalized', 'VerticalAlignment', 'baseline');
        else
            if ii == 5
                t1 = text(allH(ii), t1_position(1) * 3/2, t1_position(2), 'V(Fam)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Fam, 'HorizontalAlignment', 'center', 'Units', 'normalized', 'VerticalAlignment', 'baseline');
                t2 = text(allH(ii), t2_position(1) * 3/2, t2_position(2), 'V(Sub)', 'FontSize', fontSize_txt, 'FontWeight', 'bold', 'Color', col_Sub, 'HorizontalAlignment', 'center', 'Units', 'normalized', 'VerticalAlignment', 'baseline');
            end
        end
    end

    % Remove y labels for axes 6 and 7
    if ii > 5
        allH(ii).YAxis.TickLabel  = [];
    end

    % Add a title
    t = title(allH(ii), ['V(FFX) = ', num2str(uqVarFam(ii), '%.1f')], 'FontSize', fontSize_head, 'Color', col_FFX);
end

% Colormap
cb                   = colorbar(allH(1), 'eastoutside');
cb.Position(1)       = allH(1).Position(1) + allH(1).Position(3) + gapBetweenAxes*2;
cb.Position(2)       = allH(5).Position(2);
cb.Position(4)       = cb.Position(4) * numAxes + (numAxes-1) * vertGap;
cb.Label.String      = 'V(noise)';
cb.Label.Rotation    = 0;
cb.Label.Position(1) = (cb.Position(1) + cb.Position(3))/2;
cb.Label.Position(2) = cb.Position(4) - 0.14;
cb.FontSize          = fontSize_txt;
cb.Label.FontWeight  = 'bold';
cb.Box               = 'off';

% Common RMSE label
allH(3).YAxis.Label.String      = 'RMSE: \beta true - FEMA';
allH(3).YAxis.Label.FontSize    = fontSize_label;
allH(3).YAxis.Label.FontWeight  = 'bold';
allH(3).YAxis.Label.Position(1) = allH(3).YAxis.Label.Position(1) - 0.15;

% Make tick lengths uniform (inverse of axis scaling factor)
allH(5).YAxis.TickLength = [0.01 0.01] * 3/2;
allH(6).YAxis.TickLength = [0.01 0.01] * 9/2;
allH(7).YAxis.TickLength = [0.01 0.01] * 9;

% Make sure ticks are in the center
% https://www.mathworks.com/matlabcentral/answers/102056
numcolors       = 7;
cb.Ticks        = (1+0.5*(numcolors-1)/numcolors:(numcolors-1)/numcolors:numcolors) * 0.1;
cb.TickLabels   = 0.1:0.1:0.7;
cb.TickLength   = 0;

% Export results
print(fullfile(outDir, 'exp002-FSE-beta_true-FEMAactual_swarm.png'), '-dpng', '-r900');
print(fullfile(outDir, 'exp002-FSE-beta_true-FEMAactual_swarm.svg'), '-dsvg');
close(fig);

function [allH, fig] = initialize(numAxes, vertGap,  scalingFactor_ax5, ...
                                  scalingFactor_ax6, scalingFactor_ax7, gapBetweenAxes)
% Initialize figure
fig  = figure('Units', 'centimeters', 'Position', [10 10 18 12]);
allH = tight_subplot(numAxes, 1, [vertGap 0], [0.08 0.05], [0.08 0.1]);

% Scenario 5, 6, and 7 are plotted together with gaps in between them
% First shrink axis 5 to 2/3rd size
allH(5).Position(3) = allH(5).Position(3) * scalingFactor_ax5;

% Create two new axes
allH(6) = axes(fig);
allH(7) = axes(fig);

% Realign and shrink these new axes
allH(6).Position    = allH(5).Position;
allH(6).Position(1) = allH(5).Position(1) + allH(5).Position(3) + gapBetweenAxes;
allH(6).Position(3) = allH(6).Position(3) * scalingFactor_ax6; 

allH(7).Position    = allH(5).Position;
allH(7).Position(1) = allH(6).Position(1) + allH(6).Position(3) + gapBetweenAxes;
allH(7).Position(3) = allH(7).Position(3) * scalingFactor_ax7 + gapBetweenAxes; 
end