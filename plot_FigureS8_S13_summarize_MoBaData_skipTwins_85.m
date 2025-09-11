%% Initial settings
addpath('/ess/p697/cluster/users/parekh/software/tight_subplot');
dirOut = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/summary_MoBaData_skipTwins_85';
if not(exist(dirOut, 'dir'))
    mkdir(dirOut);
end

%% Get data
dirData     = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/data_MoBa';
load(fullfile(dirData, 'data_2025_01_21.mat'), 'dataAll');

%% Get twin info
twinInfo = readtable(fullfile(dirData, 'monoList_toDelete.txt'), 'Delimiter', '');
dataAll(ismember(dataAll.IID, twinInfo.toDelete),:) = [];

%% Make raw basis functions additionally
agevec      = dataAll.age;
eid         = dataAll.synTimePoint;
numVisits   = length(unique(eid));
knots       = zeros(numVisits, 1);
for v = 1:numVisits
    knots(v,1) = median(agevec(eid == v));
end
raw_basisFunction = createBasisFunctions(agevec, knots, 'nsk', [], 'raw');

%% Color scheme
% 6-class Dark2
colScheme = [27,158,119; 217,95,2; 117,112,179; 231,41,138; 102,166,30; 230,171,2]./255;

%% Overall histogram of age
fig   = figure('Units', 'centimeters', 'Position', [10 10 18 12]);
allH  = tight_subplot(2, 1, [0.05 0.00], [0.14 0.01], [0.115, 0.01]);
hold(allH(:), 'on');
nbins = 50;
for vis = 1:6
    b{vis} = histogram(allH(1), dataAll.age(dataAll.synTimePoint == vis), nbins, 'FaceColor', colScheme(vis,:));
end
allH(1).XTickLabelMode = 'auto';
allH(1).YTickLabelMode = 'auto';
allH(1).YLabel.String = 'Counts';
allH(1).XLabel.String = 'Age (days)';
allH(1).YLim = [0, 70000];
allH(1).YAxis.Exponent = 0;

for vis = 2:6
    histogram(allH(2), dataAll.age(dataAll.synTimePoint == vis), nbins, 'FaceColor', colScheme(vis,:));
end

allH(2).XTickLabelMode = 'auto';
allH(2).YTickLabelMode = 'auto';
allH(2).YLabel.String = 'Counts';
allH(2).XLabel.String = 'Age (days)';
ll = legend(allH(1), {'Birth', '6w', '3m', '6m', '8m', '12m'}, 'Location', 'southoutside', 'Box', 'off', 'NumColumns', 6, 'FontSize', 10);
ll.Position(2) = allH(2).Position(2) - 0.14;

print(fullfile(dirOut, 'Histogram_Age_MoBa-skipTwins_85.png'), '-dpng', '-r900');
close(fig);

%% Parallel coordinate plots: height
tmp_data_height = unstack(dataAll, 'height', 'synTimePoint', 'GroupingVariables', 'IID');
fig   = figure('Units', 'centimeters', 'Position', [10 10 18 12]);
allH  = tight_subplot(1, 1, [0.05 0.00], [0.05 0.02], [0.07, 0.01]);
pp    = parallelplot(fig, tmp_data_height{:,2:end}, 'DataNormalization', 'none');
pp.Color = [0.55 0.55 0.55];
pp.MarkerStyle = '.';
pp.MarkerSize = 10;
pp.LineAlpha = 0.02;
pp.Jitter = 0;
pp.CoordinateTickLabels = {'Birth', '6w', '3m', '6m', '8m', '12m'};
pp.DataLabel = 'Length (cm)';
print(fullfile(dirOut, 'ParallelPlot_height_skipTwins_85.png'), '-dpng', '-r900');
close(fig);

%% Parallel coordinate plots: weight
tmp_data_weight = unstack(dataAll, 'weight', 'synTimePoint', 'GroupingVariables', 'IID');
fig   = figure('Units', 'centimeters', 'Position', [10 10 18 12]);
allH  = tight_subplot(1, 1, [0.05 0.00], [0.05 0.02], [0.11, 0.015]);
pp    = parallelplot(fig, tmp_data_weight{:,2:end}, 'DataNormalization', 'none');
pp.Color = [0.55 0.55 0.55];
pp.MarkerStyle = '.';
pp.MarkerSize = 10;
pp.LineAlpha = 0.02;
pp.Jitter = 0;
pp.CoordinateTickLabels = {'Birth', '6w', '3m', '6m', '8m', '12m'};
pp.DataLabel = 'Weight (grams)';
print(fullfile(dirOut, 'ParallelPlot_weight_skipTwins_85.png'), '-dpng', '-r900');
close(fig);

%% Parallel coordinate plots: BMI
tmp_data_bmi = unstack(dataAll, 'bmi', 'synTimePoint', 'GroupingVariables', 'IID');
fig   = figure('Units', 'centimeters', 'Position', [10 10 18 12]);
allH  = tight_subplot(1, 1, [0.05 0.00], [0.05 0.02], [0.08, 0.015]);
pp    = parallelplot(fig, tmp_data_bmi{:,2:end}, 'DataNormalization', 'none');
pp.Color = [0.55 0.55 0.55];
pp.MarkerStyle = '.';
pp.MarkerSize = 10;
pp.LineAlpha = 0.02;
pp.Jitter = 0;
pp.CoordinateTickLabels = {'Birth', '6w', '3m', '6m', '8m', '12m'};
pp.DataLabel = 'BMI (Kg/m^2)';
print(fullfile(dirOut, 'ParallelPlot_bmi_skipTwins_85.png'), '-dpng', '-r900');
close(fig);

%% Get some results
dirResults = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/FEMA_Long_sAge_skipTwin85_PID';
resFEMA    = load(fullfile(dirResults, 'file_basisFunctions.mat'), '*basis*', 'settings');
knots      = resFEMA.settings.knots;

%% Visualizing splines as a function of histogram
cScheme = [27,158,119; 217,95,2; 117,112,179; 231,41,138; 102,166,30; 230,171,2; 166,118,29]./255;
[a, b] = sort(dataAll.age);
fig   = figure('Units', 'centimeters', 'Position', [10 10 18 12]);
allH  = tight_subplot(2, 1, [0.05 0.00], [0.14 0.02], [0.115, 0.01]);
hold(allH(:), 'on');
nbins = 50;
for vis = 1:6
    histogram(allH(1), dataAll.age(dataAll.synTimePoint == vis), nbins, 'FaceColor', cScheme(vis,:));
end
allH(1).XTickLabelMode = 'auto';
allH(1).YTickLabelMode = 'auto';
allH(1).YLabel.String = 'Counts';
allH(1).XLabel.String = 'Age (days)';
allH(1).YLim = [0, 70000];
allH(1).XLim = [-10 430];
allH(1).YAxis.Exponent = 0;

% Now do basis functions - raw
for bb = 1:size(raw_basisFunction,2)
    plot(allH(2), dataAll.age(b), raw_basisFunction(b,bb), 'LineStyle', '-', 'LineWidth', 1, 'Color', cScheme(bb,:));
end
allH(2).XLim = [-10 430];
allH(2).YLim = [-0.5 1.3];
allH(2).XTickLabelMode = 'auto';
allH(2).YTickLabelMode = 'auto';
allH(2).XLabel.String = 'Age (days)';

% Place knots
for kk = 1:length(knots)
    plot(allH(1), [knots(kk),knots(kk)], [0, 70000],  'LineStyle', '--', 'LineWidth', 1, 'Color', 'k');
    plot(allH(2), [knots(kk),knots(kk)], [-0.5, 1.3], 'LineStyle', '--', 'LineWidth', 1, 'Color', 'k');
end

% Add last boundary knot
plot(allH(1), [max(dataAll.age),max(dataAll.age)], [0, 70000],  'LineStyle', '--', 'LineWidth', 1, 'Color', 'k');
plot(allH(2), [max(dataAll.age),max(dataAll.age)], [-0.5, 1.3], 'LineStyle', '--', 'LineWidth', 1, 'Color', 'k');

print(fullfile(dirOut, 'Raw_BasisFunctions_skipTwins_85.png'), '-dpng', '-r900');
close(fig);

%% Visualizing splines as a function of histogram: version for analysis
cScheme = [27,158,119; 217,95,2; 117,112,179; 231,41,138; 102,166,30; 230,171,2; 166,118,29]./255;
[a, b] = sort(dataAll.age);
fig   = figure('Units', 'centimeters', 'Position', [10 10 18 12]);
allH  = tight_subplot(2, 1, [0.05 0.00], [0.14 0.02], [0.115, 0.01]);
hold(allH(:), 'on');
nbins = 50;
for vis = 1:6
    histogram(allH(1), dataAll.age(dataAll.synTimePoint == vis), nbins, 'FaceColor', cScheme(vis,:));
end
allH(1).XTickLabelMode = 'auto';
allH(1).YTickLabelMode = 'auto';
allH(1).YLabel.String = 'Counts';
allH(1).XLabel.String = 'Age (days)';
allH(1).YLim = [0, 70000];
allH(1).XLim = [-10 430];
allH(1).YAxis.Exponent = 0;

% forL{1} = plot(allH(2), dataAll.age(b), ones(length(dataAll.age),1), 'LineStyle', '-', 'LineWidth', 1, 'Color', cScheme(1,:));

% Now do basis functions
for bb = 1:size(resFEMA.basisFunction,2)
    forL{bb} = plot(allH(2), dataAll.age(b), resFEMA.basisFunction(b,bb), 'LineStyle', '-', 'LineWidth', 1, 'Color', cScheme(bb,:));
end

allH(2).XLim = [-10 430];
allH(2).YLim = [-1.1 1.1];
allH(2).XTickLabelMode = 'auto';
allH(2).YTickLabelMode = 'auto';
allH(2).XLabel.String = 'Age (days)';

% Place knots
for kk = 1:length(knots)
    plot(allH(1), [knots(kk),knots(kk)], [0, 70000], 'LineStyle', '--', 'LineWidth', 1, 'Color', 'k');
    plot(allH(2), [knots(kk),knots(kk)], [-1.1, 1.1], 'LineStyle', '--', 'LineWidth', 1, 'Color', 'k');
end

% Add last boundary knot
plot(allH(1), [max(dataAll.age),max(dataAll.age)], [0, 70000],  'LineStyle', '--', 'LineWidth', 1, 'Color', 'k');
plot(allH(2), [max(dataAll.age),max(dataAll.age)], [-1.1, 1.1], 'LineStyle', '--', 'LineWidth', 1, 'Color', 'k');

ll = legend(allH(2), vertcat(forL{:}), {'Main effect', 'BF1', 'BF2', 'BF3', 'BF4', 'BF5', 'BF6'}, 'Box', 'off', 'Orientation', 'horizontal', 'Location', 'southoutside');
ll.Position(2) = ll.Position(2) - 0.15;

print(fullfile(dirOut, 'SVD_BasisFunctions_skipTwins_85.png'), '-dpng', '-r900');
close(fig);