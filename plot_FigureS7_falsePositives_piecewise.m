%% Plot false positives: piecewise
addpath /Applications/Toolboxes/tight_subplot
workDir = '/Applications/Projects/2025-01-28_FEMA-unstructured/2025-09-04_results';
outDir = '/Users/praveshp/Library/CloudStorage/OneDrive-UniversitetetiOslo/Papers/2024-05-22_FEMA-GWAS/2025-09-04_Figures/Figure2-FalsePositives';

%% Get results
results = load(fullfile(workDir, 'summary_exp004_nosAge_null.mat'));

if ~exist(outDir, 'dir')
    mkdir(outDir);
end

col_un = [27,158,119]./255;
col_cs = [217,95,2]./255;
col_un = cellstr(sprintf('%f,%f,%f', col_un));
col_cs = cellstr(sprintf('%f,%f,%f', col_cs));
count  = 1;

% Create labels
str_xlabels = strcat(num2str(results.all_var_Fam, '%.1f'), {char(31)}, {char(31)}, ...
                     num2str(results.all_var_Sub, '%.1f'), {char(31)}, {char(31)}, ...
                     num2str(results.all_var_eps, '%.1f'));

%% Create figure
fig  = figure('Units', 'centimeters', 'Position', [10 10 18 18]);
allH = tight_subplot(6, 6, [0.07 0.05], [0.045 0.02], [0.05 0.06]);
hold(allH(:), 'on');

for ii = 1:36
    % Get ii * (1000 * 100 * 10)
    tmp2_unstrucutred = results.p_act_unstructured(ii,:,:,:);
    tmp2_compound     = results.p_act_compound(ii,:,:,:);
    doQQ(allH(ii), tmp2_unstrucutred(:), tmp2_compound(:), strrep(str_xlabels{ii}, [char(31) char(31)], ', '));
end
for ii = 1:6:36
    allH(ii).YAxis.Label.String   = 'Observed -log_{10} \itp';
    allH(ii).YAxis.Label.FontSize = 7;
end
for ii = 1:36
    allH(ii).XAxis.Label.String = 'Expected -log_{10} \itp';
    allH(ii).XAxis.Label.FontSize = 7;
end

% Legend
txt = horzcat('\color[rgb]{', col_un{:}, '}\bullet Unstructured covariance    \color[rgb]{', col_cs{:}, '}\bullet Compound symmetry');
text(allH(18), allH(18).Position(1) + allH(18).Position(3) + 0.4, -0.4, txt, 'Rotation', 90, 'FontSize', 12, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontWeight', 'bold', 'Units', 'normalized');

print(fullfile(outDir, 'QQPlots_piecewise.png'), '-dpng', '-r900');
close(fig);

function doQQ(h, pVals_us, pVals_cs, strTitle)
% Create sorted data
% Sort p values from lowest to highest
p_observed_us = sort(pVals_us);
p_observed_cs = sort(pVals_cs);

% Borrowed from Tom's ppplot
% Confidence Bands - unstructured
Ncb     = 100;
alph    = 0.05;
N_us    = length(p_observed_us);
bI_us   = 10 .^ [linspace(log10(1),log10(N_us), Ncb)'];
rI_us   = flipud(bI_us);
xx_us   = [bI_us;rI_us]/(N_us+1);
% https://en.wikipedia.org/wiki/Order_statistic#Order_statistics_sampled_from_a_uniform_distribution
yy_us   = [betainv(alph/2, bI_us, N_us-bI_us+1); betainv(1-alph/2, rI_us, N_us-rI_us+1)];

N_cs    = length(p_observed_cs);
bI_cs   = 10 .^ [linspace(log10(1),log10(N_cs), Ncb)'];
rI_cs   = flipud(bI_cs);
xx_cs   = [bI_cs;rI_cs]/(N_cs+1);
% https://en.wikipedia.org/wiki/Order_statistic#Order_statistics_sampled_from_a_uniform_distribution
yy_cs   = [betainv(alph/2, bI_cs, N_cs-bI_cs+1); betainv(1-alph/2, rI_cs, N_cs-rI_cs+1)];

% Largest -log10 p value
maxVal_us = max(max(-log10(p_observed_us)), max(-log10(yy_us)));
maxVal_cs = max(max(-log10(p_observed_cs)), max(-log10(yy_cs)));
maxVal    = max(maxVal_cs, maxVal_us);

% Create expected p values
p_expected_us = (1:length(p_observed_us)) / length(p_observed_us);
p_expected_cs = (1:length(p_observed_cs)) / length(p_observed_cs);
    
% Plot null
plot(h, [0, maxVal], [0, maxVal], 'Color', [0 0 0], 'LineStyle', '--', 'LineWidth', 1);

% Plot p values - unstructured
plot(h, -log10(p_expected_cs), -log10(p_observed_cs), '.', 'Color', [217,95,2]./255);
plot(h, -log10(p_expected_us), -log10(p_observed_us), '.', 'Color', [27,158,119]./255);
    
% Round up maxVal
maxVal = ceil(maxVal);

% Place ticks and tick labels
if maxVal > 6
    xticks(h,      0:4:maxVal);
    yticks(h,      0:4:maxVal);
    xticklabels(h, 0:4:maxVal);
    yticklabels(h, 0:4:maxVal);
else    
    % if maxVal > 6
        % xticks(h,      0:2:maxVal);
        % yticks(h,      0:2:maxVal);
        % xticklabels(h, 0:2:maxVal);
        % yticklabels(h, 0:2:maxVal);
    % else
        xticks(h,      0:1:maxVal);
        yticks(h,      0:1:maxVal);
        xticklabels(h, 0:1:maxVal);
        yticklabels(h, 0:1:maxVal);
    % end
end

% Confidence interval
ciBand = fill(h, -log10(xx_us), -log10(yy_us), [117,112,179]./255, 'linestyle', 'none', 'facealpha', 0.2);
uistack(ciBand,'top');

ciBand = fill(h, -log10(xx_cs), -log10(yy_cs), [117,112,179]./255, 'linestyle', 'none', 'facealpha', 0.2);
uistack(ciBand,'top');
    
% Customize axes limits
xlim(h, [0  maxVal+0.001]);
ylim(h, [0  maxVal+0.001]);

% Change font size for the tick labels
h.FontSize = 8;

h.XAxis.TickLabelRotation = 0;
h.YAxis.TickLabelRotation = 0;

% Put a title
title(h, ['F, S, E: ', strTitle], 'FontSize', 8);
end