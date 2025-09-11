%% Plot false positives
addpath /Applications/Toolboxes/tight_subplot
workDir = '/Applications/Projects/2025-01-28_FEMA-unstructured/2025-09-04_results';

%% Get results
results = load(fullfile(workDir, 'summary_exp004_nosAge_null.mat'));
outDir = '/Users/praveshp/Library/CloudStorage/OneDrive-UniversitetetiOslo/Papers/2024-05-22_FEMA-GWAS/2025-09-04_Figures/Figure2-FalsePositives';

if ~exist(outDir, 'dir')
    mkdir(outDir);
end

col_un = [27,158,119]./255;
col_cs = [217,95,2]./255;
col_un_txt = cellstr(sprintf('%f,%f,%f', col_un));
col_cs_txt = cellstr(sprintf('%f,%f,%f', col_cs));

%% Make a table of average number of false positives (actual)
thresh_p = [0.05, 0.01, 0.001];
res_act_FP_un = zeros(36,length(thresh_p));
res_act_FP_cs = zeros(36,length(thresh_p));

dist_act_FP_un = zeros(36,1000,length(thresh_p));
dist_act_FP_cs = zeros(36,1000,length(thresh_p));

for thresh = 1:length(thresh_p)
    % Sum over 10 y variables, 100 X varialbes = 1000 values, averaged
    % across 1000 repeats
    res_act_FP_un(:,thresh) = round(mean(sum(sum(results.p_act_unstructured < thresh_p(thresh),4),3),2));
    res_act_FP_cs(:,thresh) = round(mean(sum(sum(results.p_act_compound < thresh_p(thresh),4),3),2));

    dist_act_FP_un(:,:,thresh) = round((sum(sum(results.p_act_unstructured < thresh_p(thresh),4),3)));
    dist_act_FP_cs(:,:,thresh) = round((sum(sum(results.p_act_compound < thresh_p(thresh),4),3)));
end

%% Make a table of average number of false positives (compiled)
thresh_p = [0.05, 0.01, 0.001];
res_com_FP_un = zeros(36,length(thresh_p));
res_com_FP_cs = zeros(36,length(thresh_p));

dist_com_FP_un = zeros(36,1000,length(thresh_p));
dist_com_FP_cs = zeros(36,1000,length(thresh_p));

for thresh = 1:length(thresh_p)
    % Sum over 10 y variables, 100 X varialbes = 1000 values, averaged
    % across 1000 repeats
    res_com_FP_un(:,thresh) = round(mean(sum(sum(results.p_com_unstructured < thresh_p(thresh),4),3),2));
    res_com_FP_cs(:,thresh) = round(mean(sum(sum(results.p_com_compound < thresh_p(thresh),4),3),2));

    dist_com_FP_un(:,:,thresh) = round((sum(sum(results.p_com_unstructured < thresh_p(thresh),4),3)));
    dist_com_FP_cs(:,:,thresh) = round((sum(sum(results.p_com_compound < thresh_p(thresh),4),3)));
end

%% Make QQ plot (actual)
fig  = figure('PaperUnits', 'centimeters', 'PaperPositionMode', 'manual', ...
             'PaperSize', [9 9], 'PaperPosition', [0 0 9 9], ...
             'Units', 'centimeters', 'Position', [10 10 9 9]);
allH = tight_subplot(1, 1, [0.00 0.00], [0.2 0.01], [0.14 0.01]);
hold(allH(:), 'on');

doQQ(allH(1), results.p_act_unstructured(:), results.p_act_compound(:));

% Legend
txt = horzcat('\color[rgb]{', col_un_txt{:}, '}\bullet Unstructured covariance    \color[rgb]{', col_cs_txt{:}, '}\bullet Compound symmetry');
text(allH(1), allH(1).XAxis.Limits(2)/2 - 0.5, allH(1).YAxis.Limits(1) - 7.5, txt, 'Rotation', 0, 'FontSize', 9, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontWeight', 'bold');

allH(1).XAxis.Label.String = '\bfExpected -log_{10} \itp\rm\bf values';
allH(1).YAxis.Label.String = '\bfObserved -log_{10} \itp\rm\bf values';

allH(1).XAxis.Label.FontSize = 10;
allH(1).YAxis.Label.FontSize = 10;

print(fullfile(outDir, 'QQ_exp004_nosAge_null_AllValues.png'), '-dpng', '-r900');
print(fullfile(outDir, 'QQ_exp004_nosAge_null_AllValues.svg'), '-dsvg', '-vector');
print(fullfile(outDir, 'QQ_exp004_nosAge_null_AllValues.pdf'), '-dpdf', '-vector');
close(fig);

%% Make box plots across alpha values
fig  = figure('PaperUnits', 'centimeters', 'PaperPositionMode', 'manual', ...
             'PaperSize', [9 9], 'PaperPosition', [0 0 9 9], ...
             'Units', 'centimeters', 'Position', [10 10 9 9]);
allH = tight_subplot(1, 3, [0.00 0.06], [0.1 0.05], [0.14 0.01]);
hold(allH(:), 'on');
box(allH(:), 'off');

b = boxchart(allH(1), [res_act_FP_un(:,1); res_act_FP_cs(:,1)], 'GroupByColor', [ones(36,1); ones(36,1)*2], 'JitterOutliers','off');
b(1).BoxFaceColor = col_un;
b(1).MarkerColor  = col_un;
b(1).MarkerSize   = 4;
b(2).BoxFaceColor = col_cs;
b(2).MarkerColor  = col_cs;
b(2).MarkerSize   = 4;
allH(1).XTick     = [];
allH(1).YLim      = [48.5 53.5];
allH(1).YTick     = 49:54;
allH(1).YTickLabelMode = 'auto';
allH(1).Title.String = '\alpha = 0.05';
allH(1).Title.FontWeight = 'normal';

b = boxchart(allH(2), [res_act_FP_un(:,2); res_act_FP_cs(:,2)], 'GroupByColor', [ones(36,1); ones(36,1)*2], 'JitterOutliers','off');
b(1).BoxFaceColor = col_un;
b(1).MarkerColor  = col_un;
b(1).MarkerSize   = 4;
b(2).BoxFaceColor = col_cs;
b(2).MarkerColor  = col_cs;
b(2).MarkerSize   = 4;
allH(2).XTick     = [];
allH(2).YLim      = [9.5 12.5];
allH(2).YTick     = 10:12;
allH(2).YTickLabelMode = 'auto';
allH(2).Title.String = '\alpha = 0.01';
allH(2).Title.FontWeight = 'normal';

b = boxchart(allH(3), [res_act_FP_un(:,3); res_act_FP_cs(:,3)], 'GroupByColor', [ones(36,1); ones(36,1)*2], 'JitterOutliers','off');
b(1).BoxFaceColor = col_un;
b(1).MarkerColor  = col_un;
b(1).MarkerSize   = 4;
b(2).BoxFaceColor = col_cs;
b(2).MarkerColor  = col_cs;
b(2).MarkerSize   = 4;
allH(3).XTick     = [];
allH(3).YLim      = [0.5 2.5];
allH(3).YTick     = 1:2;
allH(3).YTickLabelMode = 'auto';
allH(3).Title.String = '\alpha = 0.001';
allH(3).Title.FontWeight = 'normal';

txt = horzcat('\color[rgb]{', col_un_txt{:}, '} Unstructured covariance    \color[rgb]{', col_cs_txt{:}, '} Compound symmetry');
text(allH(1), 3.5, allH(1).YAxis.Limits(1) - 0.45, txt, 'Rotation', 0, 'FontSize', 9, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontWeight', 'bold');

allH(1).YAxis.Label.String = '\bfAverage number of false positives (out of 1,000)';
allH(1).YAxis.Label.FontSize = 10;

print(fullfile(outDir, 'BoxPlot_exp004_nosAge_null_FP.png'), '-dpng', '-r900');
print(fullfile(outDir, 'BoxPlot_exp004_nosAge_null_FP.svg'), '-dsvg', '-vector');
print(fullfile(outDir, 'BoxPlot_exp004_nosAge_null_FP.pdf'), '-dpdf', '-vector');
close(fig);


function doQQ(h, pVals_us, pVals_cs)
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
    xticks(h,      0:1:maxVal);
    yticks(h,      0:1:maxVal);
    xticklabels(h, 0:1:maxVal);
    yticklabels(h, 0:1:maxVal);
end

% Confidence interval
ciBand = fill(h, -log10(xx_us), -log10(yy_us), [117,112,179]./255, 'linestyle', 'none', 'facealpha', 0.4);
uistack(ciBand,'top');

ciBand = fill(h, -log10(xx_cs), -log10(yy_cs), [117,112,179]./255, 'linestyle', 'none', 'facealpha', 0.4);
uistack(ciBand,'top');
    
% Customize axes limits
xlim(h, [0  maxVal+0.001]);
ylim(h, [0  maxVal+0.001]);

% Change font size for the tick labels
h.FontSize = 9;

h.XAxis.TickLabelRotation = 0;
h.YAxis.TickLabelRotation = 0;

% l1 = plot(h, NaN, NaN, '.', 'Color', [217,95,2]./255, 'MarkerSize',   15);
% l2 = plot(h, NaN, NaN, '.', 'Color', [27,158,119]./255, 'MarkerSize', 15);

% ll = legend(h, [l1, l2], {'Compound symmmetry', 'Unstructured covariance'}, ...
    % 'Orientation', 'horizontal', 'Location', 'southoutside', 'Box', 'off', 'NumColumns', 2, 'FontSize', 9);
% ll.Position(1) = h.Position(1);
% ll.Position(2) = ll.Position(2) - 0.2;

end