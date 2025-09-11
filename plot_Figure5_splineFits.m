workDir  = '/Applications/Projects/2025-01-28_FEMA-unstructured/2025-09-04_results';
res_long = load(fullfile(workDir, 'SummaryStatistics-FEMA-Long-sAge_Chunk-.mat'), 'Wald*', 'logp*', 'Chr', 'rsID', 'BP');
res_main = load(fullfile(workDir, 'SummaryStatistics-FEMA-Long-mainAge_Chunk-.mat'), 'logp*');
Chr      = res_long.Chr;
BP       = res_long.BP;
rsID     = res_long.rsID;
outDir   = '/Users/praveshp/Library/CloudStorage/OneDrive-UniversitetetiOslo/Papers/2024-05-22_FEMA-GWAS/2025-09-04_Figures/splineFits';

if ~exist(outDir, 'dir')
    mkdir(outDir);
end

%% Counting
GWASThresh = 5e-8;
num_sig_SNPs_long = sum(res_long.Wald_p < GWASThresh);
num_sig_SNPs_main = sum(res_main.logpValues > -log10(GWASThresh));

%% Some settings
% 10-class Paired
% col_scheme = [166,206,227; 31,120,180;  178,223,138; 51,160,44;   251,154,153; ...
%               227,26,28;   253,191,111; 255,127,0;   202,178,214; 106,61,154]./255;
% Switching up the ordering so that darker colours are odd
col_scheme = [31,120,180;  166,206,227; 51,160,44;   178,223,138; 
              227,26,28;   251,154,153; 255,127,0;   253,191,111; 106,61,154; 202,178,214]./255;

%% Which SNPs to examine: height
cutOff_height = 11.5;
howMany = 1;
wch_Chr_ht = unique(Chr(-log10(res_long.Wald_p(:,1)) > cutOff_height));
% wch_Chr_ht = unique(Chr(-log10(Wald_p(:,1)) - res_main.logpValues(:,1) > cutOff_height)); 

% Top based on p value per chromosome and overall filtered
wch_rsID_ht = cell(howMany,length(wch_Chr_ht));
wch_BP_ht   = zeros(howMany,length(wch_Chr_ht));
wch_logp_ht = zeros(howMany,length(wch_Chr_ht));
for chr  = 1:length(wch_Chr_ht)
    loc  = Chr == wch_Chr_ht(chr);
    tmp1 = rsID(loc);
    tmp2 = BP(loc);
    [wch_logp_ht(:,chr), b] = maxk(-log10(res_long.Wald_p(loc,1)), howMany);
    wch_rsID_ht(:,chr) = tmp1(b);
    wch_BP_ht(:,chr)   = tmp2(b);
end
wch_height = ismember(rsID, wch_rsID_ht(:));

prominentMarkers_height.Chr  = wch_Chr_ht;
prominentMarkers_height.BP   = wch_BP_ht;
prominentMarkers_height.logp = wch_logp_ht;
prominentMarkers_height.rsID = wch_rsID_ht;

%% Which SNPs to examine: weight
cutOff_weight = 16.8;
howMany = 1;
wch_Chr_wt = unique(Chr(-log10(res_long.Wald_p(:,2)) > cutOff_weight));

% Top based on p value per chromosome and overall filtered
wch_rsID_wt = cell(howMany,length(wch_Chr_wt));
wch_BP_wt   = zeros(howMany,length(wch_Chr_wt));
wch_logp_wt = zeros(howMany,length(wch_Chr_wt));
for chr  = 1:length(wch_Chr_wt)
    loc  = Chr == wch_Chr_wt(chr);
    tmp1 = rsID(loc);
    tmp2 = BP(loc);
    [wch_logp_wt(:,chr), b] = maxk(-log10(res_long.Wald_p(loc,2)), howMany);
    wch_rsID_wt(:,chr) = tmp1(b);
    wch_BP_wt(:,chr)   = tmp2(b);
end
wch_weight = ismember(rsID, wch_rsID_wt(:));

prominentMarkers_weight.Chr  = wch_Chr_wt;
prominentMarkers_weight.BP   = wch_BP_wt;
prominentMarkers_weight.logp = wch_logp_wt;
prominentMarkers_weight.rsID = wch_rsID_wt;

%% Which SNPs to examine: BMI
cutOff_BMI = 16;
howMany = 1;
wch_Chr_bmi = unique(Chr(-log10(res_long.Wald_p(:,3)) > cutOff_BMI));

% Top based on p value per chromosome and overall filtered
wch_rsID_bmi = cell(howMany,length(wch_Chr_bmi));
wch_BP_bmi   = zeros(howMany,length(wch_Chr_bmi));
wch_logp_bmi = zeros(howMany,length(wch_Chr_bmi));
for chr  = 1:length(wch_Chr_bmi)
    loc  = Chr == wch_Chr_bmi(chr);
    tmp1 = rsID(loc);
    tmp2 = BP(loc);
    [wch_logp_bmi(:,chr), b] = maxk(-log10(res_long.Wald_p(loc,3)), howMany);
    wch_rsID_bmi(:,chr) = tmp1(b);
    wch_BP_bmi(:,chr)   = tmp2(b);
end
wch_bmi = ismember(rsID, wch_rsID_bmi(:));

prominentMarkers_bmi.Chr  = wch_Chr_bmi;
prominentMarkers_bmi.BP   = wch_BP_bmi;
prominentMarkers_bmi.logp = wch_logp_bmi;
prominentMarkers_bmi.rsID = wch_rsID_bmi;

%% Length
[allPoints_txt, ax1_ns_points, ax1_si_points, ax2_ns_points, ax2_si_points, allH, allPoints, GWASline] = ...
 do_plotMiami(Chr, BP, -log10(abs(res_long.Wald_p(:,1))), res_main.logpValues(:,1), [], prominentMarkers_height, 'Length', '', '', 'diverge-diff2', 0:10:50, col_scheme);

for ii = 1:length(allPoints_txt)
    allPoints_txt{ii}.Units = 'centimeters';
end

% Move these points by 2mm
for ii = [1,3,5:9]
    allPoints_txt{ii}.Position(1) = allPoints_txt{ii}.Position(1) + 0.2;
end

allPoints_txt{2}.Position(1)  = allPoints_txt{2}.Position(1)  - 1.1;
allPoints_txt{4}.Position(1)  = allPoints_txt{4}.Position(1)  - 1.2;
allPoints_txt{10}.Position(1) = allPoints_txt{10}.Position(1) - 1.1;

print(fullfile(outDir, 'Length_forReference.png'), '-dpng', '-r900', '-vector');

% Make non significant points invisible
for ii = 1:22
    ax1_ns_points{ii}.Visible = 'off';
    ax2_ns_points{ii}.Visible = 'off';
end

print(fullfile(outDir, 'Length_sigPoints.pdf'), '-dpdf', '-vector');

% Now make significant points invisible
for ii = 1:22
    ax1_ns_points{ii}.Visible = 'on';
    ax2_ns_points{ii}.Visible = 'on';
    ax1_si_points{ii}.Visible = 'off';
    ax2_si_points{ii}.Visible = 'off';
end
allH(1).XAxis.Visible = 'off';
allH(2).XAxis.Visible = 'off';
allH(1).YAxis.Visible = 'off';
allH(2).YAxis.Visible = 'off';
allH(1).Title.Visible = 'off';

for ii = 1:length(allPoints_txt)
    allPoints_txt{ii}.Visible = 'off';
end
for ii = 1:length(allPoints)
    allPoints{ii}.Visible = 'off';
end
GWASline{1}.Visible = 'off';
GWASline{2}.Visible = 'off';

print(fullfile(outDir, 'Length_nonsigPoints.png'), '-dpng', '-r1200');

% print(fullfile(outDir, 'Length.pdf'), '-dpdf', '-vector');
% print(fullfile(outDir, 'Length.tiff'), '-dtiffn', '-r900');
close;

%% Weight
[allPoints_txt, ax1_ns_points, ax1_si_points, ax2_ns_points, ax2_si_points, allH, allPoints, GWASline] = ...
 do_plotMiami(Chr, BP, -log10(abs(res_long.Wald_p(:,2))), abs(res_main.logpValues(:,2)), [], prominentMarkers_weight, 'Weight', '', '', 'diverge-diff2', 0:10:50, col_scheme);
for ii = 1:length(allPoints_txt)
    allPoints_txt{ii}.Units = 'centimeters';
end

% Move these points by 2mm
for ii = [1:5, 8:10]
    allPoints_txt{ii}.Position(1) = allPoints_txt{ii}.Position(1) + 0.2;
end
allPoints_txt{6}.Position(1)  = allPoints_txt{6}.Position(1) - 1.45;
allPoints_txt{7}.Position(2)  = allPoints_txt{7}.Position(2) + 0.25;

print(fullfile(outDir, 'Weight_forReference.png'), '-dpng', '-r900', '-vector');

% Make non significant points invisible
for ii = 1:22
    ax1_ns_points{ii}.Visible = 'off';
    ax2_ns_points{ii}.Visible = 'off';
end

print(fullfile(outDir, 'Weight_sigPoints.pdf'), '-dpdf', '-vector');

% Now make significant points invisible
for ii = 1:22
    ax1_ns_points{ii}.Visible = 'on';
    ax2_ns_points{ii}.Visible = 'on';
    ax1_si_points{ii}.Visible = 'off';
    ax2_si_points{ii}.Visible = 'off';
end
allH(1).XAxis.Visible = 'off';
allH(2).XAxis.Visible = 'off';
allH(1).YAxis.Visible = 'off';
allH(2).YAxis.Visible = 'off';
allH(1).Title.Visible = 'off';

for ii = 1:length(allPoints_txt)
    allPoints_txt{ii}.Visible = 'off';
end
for ii = 1:length(allPoints)
    allPoints{ii}.Visible = 'off';
end
GWASline{1}.Visible = 'off';
GWASline{2}.Visible = 'off';

print(fullfile(outDir, 'Weight_nonsigPoints.png'), '-dpng', '-r1200');
close;

%% BMI
[allPoints_txt, ax1_ns_points, ax1_si_points, ax2_ns_points, ax2_si_points, allH, allPoints, GWASline] = ...
 do_plotMiami(Chr, BP, -log10(abs(res_long.Wald_p(:,3))), abs(res_main.logpValues(:,3)), [], prominentMarkers_bmi, 'BMI', '', '', 'diverge-diff2', 0:10:70, col_scheme);
for ii = 1:length(allPoints_txt)
    allPoints_txt{ii}.Units = 'centimeters';
end

% Move these points by 2mm
for ii = [1:3, 5:6, 8, 10]
    allPoints_txt{ii}.Position(1) = allPoints_txt{ii}.Position(1) + 0.2;
end
allPoints_txt{4}.Position(1)  = allPoints_txt{4}.Position(1) - 1.35;
allPoints_txt{7}.Position(2)  = allPoints_txt{7}.Position(2) + 0.25;
allPoints_txt{9}.Position(1)  = allPoints_txt{9}.Position(1) - 1.2;

print(fullfile(outDir, 'BMI_forReference.png'), '-dpng', '-r900', '-vector');

% Make non significant points invisible
for ii = 1:22
    ax1_ns_points{ii}.Visible = 'off';
    ax2_ns_points{ii}.Visible = 'off';
end

print(fullfile(outDir, 'BMI_sigPoints.pdf'), '-dpdf', '-vector');

% Now make significant points invisible
for ii = 1:22
    ax1_ns_points{ii}.Visible = 'on';
    ax2_ns_points{ii}.Visible = 'on';
    ax1_si_points{ii}.Visible = 'off';
    ax2_si_points{ii}.Visible = 'off';
end
allH(1).XAxis.Visible = 'off';
allH(2).XAxis.Visible = 'off';
allH(1).YAxis.Visible = 'off';
allH(2).YAxis.Visible = 'off';
allH(1).Title.Visible = 'off';

for ii = 1:length(allPoints_txt)
    allPoints_txt{ii}.Visible = 'off';
end
for ii = 1:length(allPoints)
    allPoints{ii}.Visible = 'off';
end
GWASline{1}.Visible = 'off';
GWASline{2}.Visible = 'off';

print(fullfile(outDir, 'BMI_nonsigPoints.png'), '-dpng', '-r1200');
close;

%% Get spline effects
load(fullfile(workDir, 'splineFits_bf.mat'), 'beta_bf_ht', 'SE_bf_ht');
beta_bf_ht = beta_bf_ht(:,wch_height);
SE_bf_ht   = SE_bf_ht(:,wch_height);

load(fullfile(workDir, 'splineFits_bf.mat'), 'beta_bf_wt', 'SE_bf_wt');
beta_bf_wt = beta_bf_wt(:,wch_weight);
SE_bf_wt   = SE_bf_wt(:,wch_weight);

load(fullfile(workDir, 'splineFits_bf.mat'), 'beta_bf_bmi', 'SE_bf_bmi');
beta_bf_bmi = beta_bf_bmi(:,wch_bmi);
SE_bf_bmi   = SE_bf_bmi(:,wch_bmi);

load(fullfile(workDir, 'file_basisFunctions.mat'), 'Xvars');

%% Initialize figure
fig = figure('PaperUnits', 'centimeters', 'PaperPositionMode', 'manual', ...
             'PaperSize', [18 5.5], 'PaperPosition', [0 0 18 5.5], ...
             'Units', 'centimeters', 'Position', [10 10 18 5.5]);
allH = tight_subplot(1, 3, [0.09 0.065], [0.2 0.08], [0.085 0.02]);

% Height
hold(allH(:), 'on');
ovMax = max(abs(beta_bf_ht), [], 'all');
ovMax = ovMax + ovMax*0.2;
for snps = 1:size(beta_bf_ht,2)
    tmp_se = SE_bf_ht(:,snps);
    h = fill(allH(1), [Xvars; flipud(Xvars)]', [beta_bf_ht(:,snps) + tmp_se; flipud(beta_bf_ht(:,snps) - tmp_se)]', col_scheme(snps,:), 'FaceAlpha', 0.2, 'LineStyle', 'none');
    plot(allH(1), Xvars, beta_bf_ht(:,snps), 'LineStyle', '-', 'Color', col_scheme(snps,:), 'LineWidth', 0.25);
    uistack(h, 'top');
end
allH(1).XLim = [0 400];
allH(1).XTick = 0:100:400;
% allH(1).XTick = [0 42 90 180 240 365];
% allH(1).XTickLabel = {'Birth', '6w', '3m', '6m', '8m', '1y'}';
% allH(1).XAxis.TickLabelRotation = 90;
allH(1).YLim = [-ovMax ovMax];
allH(1).XTickLabelMode = 'auto';
allH(1).YTickLabelMode = 'auto';

% Weight
ovMax = max(abs(beta_bf_wt), [], 'all');
ovMax = ovMax + ovMax*0.2;
for snps = 1:size(beta_bf_wt,2)
    tmp_se = SE_bf_wt(:,snps);
    h = fill(allH(2), [Xvars; flipud(Xvars)]', [beta_bf_wt(:,snps) + tmp_se; flipud(beta_bf_wt(:,snps) - tmp_se)]', col_scheme(snps,:), 'FaceAlpha', 0.2, 'LineStyle', 'none');
    plot(allH(2), Xvars, beta_bf_wt(:,snps), 'LineStyle', '-', 'Color', col_scheme(snps,:), 'LineWidth', 0.25);
    uistack(h, 'top');
end
allH(2).YTick = -0.05:0.025:0.05;
allH(2).XLim = [0 400];
allH(2).XTick = 0:100:400;
allH(2).YLim = [-ovMax ovMax];
allH(2).XTickLabelMode = 'auto';
allH(2).YTickLabelMode = 'auto';

% BMI
ovMax = max(abs(beta_bf_bmi), [], 'all');
ovMax = ovMax + ovMax*0.2;
for snps = 1:size(beta_bf_bmi,2)
    tmp_se = SE_bf_bmi(:,snps);
    h = fill(allH(3), [Xvars; flipud(Xvars)]', [beta_bf_bmi(:,snps) + tmp_se; flipud(beta_bf_bmi(:,snps) - tmp_se)]', col_scheme(snps,:), 'FaceAlpha', 0.2, 'LineStyle', 'none');
    plot(allH(3), Xvars, beta_bf_bmi(:,snps), 'LineStyle', '-', 'Color', col_scheme(snps,:), 'LineWidth', 0.25);
    uistack(h, 'top');
end
allH(3).YLim = [-ovMax ovMax];
allH(3).XLim = [0 400];
allH(3).XTick = 0:100:400;
allH(3).XTickLabelMode = 'auto';
allH(3).YTickLabelMode = 'auto';

allH(1).XAxis.Label.String = 'Age (days)';
allH(2).XAxis.Label.String = 'Age (days)';
allH(3).XAxis.Label.String = 'Age (days)';
allH(1).YAxis.Label.String = 'Cross-sectional SNP effect over time (\eta)';
allH(1).YAxis.Label.FontSize = 7;
allH(1).Title.String = 'Length';
allH(2).Title.String = 'Weight';
allH(3).Title.String = 'BMI';

print(fullfile(outDir, 'Trajectories.png'), '-dpng', '-r900', '-vector');
print(fullfile(outDir, 'Trajectories.pdf'), '-dpdf', '-vector');
close;

%% Check monotonicity?
is_monotonic_length = false(1,10);
is_monotonic_weight = false(1,10);
is_monotonic_bmi    = false(1,10);
for snp = 1:10
    is_monotonic_length(1,snp) = issorted(beta_bf_ht(:,snp),  'monotonic');
    is_monotonic_weight(1,snp) = issorted(beta_bf_wt(:,snp),  'monotonic');
    is_monotonic_bmi(1,snp)    = issorted(beta_bf_bmi(:,snp), 'monotonic');
end

function [allPoints_txt, ax1_ns_points, ax1_si_points, ax2_ns_points, ax2_si_points, allH, allPoints, GWASline] = ...
         do_plotMiami(Chr, bpLoc, logpVals1, logpVals2, filter_thresh, prominentMarkers, strTitle1, strTitle2, GWASThresh, style, tickOverride, col_scheme)
% Function to create a Miami plot (aka mirrored Manhattan plot)
%% Inputs:
% Chr:          [g x 1]     numeric vector of values indicating chromosome
%                           number for every genetic variant g
%
% bpLoc:        [g x 1]     numeric vector of values indicating the base
%                           pair location for every genetic variant g
%
% logpVals1:    [g x 1]     numeric vector of values indicating the first
%                           set of -log10 p values for every genetic variant
%
% logpVals2:    [g x 1]     numeric vector of values indicating the second
%                           set of -log10 p values for every genetic variant
%
% strTitle1:    <character> text to use as a title for the top plot (optional)
%
% strTitle2:    <character> text to use as a title for the bottom plot (optional)
%
% markers:      <numeric>   vector of values to use as tick values for y
%                           axis (optional)
%
% GWSAThresh:   <numeric>   number indicating the GWAS significance
%                           threshold level; assumes -log10 p value; 
%                           (default: -log10(5 x 10^-8))
%
% style:        <character> should be one of the following (see Notes):
%                               * 'mono'
%                               * 'dark'
%                               * 'dark-diff' (default)
%                               * 'diverge'
%                               * 'diverge-diff'
%
%% TO-DO:
% Reintroduce the reading of summary statistics file
% Detect and handle sex chromosomes
% Remove fixed number of chromosomes
% Handle situation where one or more chromosome(s) may be missing
% Add space between chromosomes
% Handle missing / NaN / Inf values
% Detect p values instead of -log10 p values
% Allow an axis handle to be passed in
% Allow for custom y axis ticks
% Add chromosome labels

% Check inputs
% Check strTitle1
if ~exist('strTitle1', 'var') || isempty(strTitle1)
    doTitle1  = false;
else
    doTitle1 = true;
end

% Check strTitle2
if ~exist('strTitle2', 'var') || isempty(strTitle2)
    doTitle2  = false;
else
    doTitle2 = true;
end

% Check GWASThresh
if ~exist('GWASThresh', 'var') || isempty(GWASThresh)
    GWASThresh = -log10(5e-08);
end

% Check style
if ~exist('style', 'var') || isempty(style)
    style = 'dark-diff';
else
    style = lower(style);
    if ~ismember(style, {'mono', 'dark', 'diverge', 'dark-diff', 'diverge-diff', 'stark', 'diverge-diff2'})
        error('Unknown style type provided; should be one of: mono, dark, diverge, dark-diff, diverge-diff, stark, diverge-diff2');
    end
end

% Some sanity checks on p values
% Delete any NaN, Inf, or complex values
locNaN  = isnan(logpVals1)      | isnan(logpVals2);
locInf  = isinf(logpVals1)      | isinf(logpVals2);
locImag = imag(logpVals1) ~= 0  | imag(logpVals2) ~= 0;
locDel  = locNaN | locInf | locImag;

if sum(locDel) > 0
    warning(['Removing ', num2str(sum(locNaN)),  ' NaN values, ',     ...
                          num2str(sum(locInf)),  ' Inf values, and ', ...
                          num2str(sum(locImag)), ' complex valued p values']);
    logpVals1(locDel) = [];
    logpVals2(locDel) = [];
    Chr(locDel)       = [];
    bpLoc(locDel)     = [];
end

% Ensure we are working with unsigned p values
logpVals1 = abs(logpVals1);
logpVals2 = abs(logpVals2);

% Get rid of some p values if user wants
if exist('filter_thresh', 'var') && ~isempty(filter_thresh)
    toDelete = logpVals1 < filter_thresh & logpVals2 < filter_thresh;
    logpVals1(toDelete) = [];
    logpVals2(toDelete) = [];
    Chr(toDelete)       = [];
    bpLoc(toDelete)     = [];
    ovMin = filter_thresh;
else
    ovMin = 0;
end

% Overall max
max_ax1 = max(logpVals1, [], 'all');
max_ax2 = max(logpVals2, [], 'all');
ovMax   = max([logpVals1; logpVals2], [], 'all');

%% Convert second set of p values to negative values
logpVals2 = -logpVals2;

%% Style configuration
switch(style)
    case 'mono'
        % Single colour: 3-class Dark2 [colorbrewer2.org]
        colOdd_ax1      = [117,112,179]./255;
        colEven_ax1     = [117,112,179]./255;
        colOdd_ns_ax1   = [117,112,179]./255;
        colEven_ns_ax1  = [117,112,179]./255;
        col_thresh  = [217,95,2]./255;

        colOdd_ax2      = [117,112,179]./255;
        colEven_ax2     = [117,112,179]./255;
        colOdd_ns_ax2   = [117,112,179]./255;
        colEven_ns_ax2  = [117,112,179]./255;

    case 'dark'
        % Two colours: 3-class Dark2 [colorbrewer2.org]
        colOdd_ax1      = [27,158,119]./255;
        colEven_ax1     = [117,112,179]./255;
        colOdd_ns_ax1   = [27,158,119]./255;
        colEven_ns_ax1  = [117,112,179]./255;
        col_thresh  = [217,95,2]./255;

        colOdd_ax2      = [27,158,119]./255;
        colEven_ax2     = [117,112,179]./255;
        colOdd_ns_ax2   = [27,158,119]./255;
        colEven_ns_ax2  = [117,112,179]./255;

    case 'diverge'
        % Define colours - 3-class BrBG [colorbrewer2.org]
        colOdd_ax1      = [216,179,101]./255;
        colEven_ax1     = [90,180,172]./255;        
        colOdd_ns_ax1   = [216,179,101]./255;
        colEven_ns_ax1  = [90,180,172]./255;
        col_thresh  = [0 0 0];

        colOdd_ax2      = [216,179,101]./255;
        colEven_ax2     = [90,180,172]./255;        
        colOdd_ns_ax2   = [216,179,101]./255;
        colEven_ns_ax2  = [90,180,172]./255;

    case 'dark-diff'
        % Define colours - 3-class Dark2 [colorbrewer2.org]
        colOdd_ax1  = [27,158,119]./255;
        colEven_ax1 = [117,112,179]./255;
        
        % Define colours - 3-class Set2 [colorbrewer2.org]
        colOdd_ns_ax1  = [102,194,165]./255;
        colEven_ns_ax1 = [141,160,203]./255;

        % Color threshold
        col_thresh = [217,95,2]./255;

        colOdd_ax2  = [27,158,119]./255;
        colEven_ax2 = [117,112,179]./255;
        
        % Define colours - 3-class Set2 [colorbrewer2.org]
        colOdd_ns_ax2  = [102,194,165]./255;
        colEven_ns_ax2 = [141,160,203]./255;

    case 'diverge-diff'
        % Define colours: 4-class BrBG
        colOdd_ax1      = [166,97,26]./255;
        colEven_ax1     = [1,133,113]./255;
        colOdd_ns_ax1   = [223,194,125]./255;
        colEven_ns_ax1  = [128,205,193]./255;
        col_thresh  = [0 0 0];

        colOdd_ax2      = [166,97,26]./255;
        colEven_ax2     = [1,133,113]./255;
        colOdd_ns_ax2   = [223,194,125]./255;
        colEven_ns_ax2  = [128,205,193]./255;        

    case 'diverge-diff2'
        % Define colours: 4-class BrBG
        colOdd_ax1      = [166,97,26]./255;
        colEven_ax1     = [1,133,113]./255;
        colOdd_ns_ax1   = [223,194,125]./255;
        colEven_ns_ax1  = [128,205,193]./255;
        col_thresh  = [0 0 0];

        % Define colours: 4-class PRGn
        colOdd_ax2      = [123,50,148]./255;
        colEven_ax2     = [0,136,55]./255;
        colOdd_ns_ax2   = [194,165,207]./255;
        colEven_ns_ax2  = [166,219,160]./255;        
        
        % % Define colours: 4-class PuOr
        % colOdd_ax2      = [230,97,1]./255;
        % colEven_ax2     = [94,60,153]./255;
        % colOdd_ns_ax2   = [253,184,99]./255;
        % colEven_ns_ax2  = [178,171,210]./255;

    case 'stark'
        % Define colours: 6-class BrBG
        colOdd_ax1      = [140,81,10]./255;
        colEven_ax1     = [1,102,94]./255;        
        colOdd_ns_ax1   = [246,232,195]./255;
        colEven_ns_ax1  = [199,234,229]./255;
        col_thresh  = [0 0 0];

        colOdd_ax2      = [140,81,10]./255;
        colEven_ax2     = [1,102,94]./255;        
        colOdd_ns_ax2   = [246,232,195]./255;
        colEven_ns_ax2  = [199,234,229]./255;
end

%% Create figure
fig = figure('PaperUnits', 'centimeters', 'PaperPositionMode', 'manual', ...
             'PaperSize', [18 5.5], 'PaperPosition', [0 0 18 5.5], ...
             'Units', 'centimeters', 'Position', [10 10 18 5.5]);
% if doTitle1 || doTitle2
allH = tight_subplot(2, 1, [0.09 0.00], [0.01 0.02], [0.06 0.01]);
% else
    % allH = tight_subplot(2, 1, [0.09 0.00], [0.01 0.01], [0.1 0.01]);
% end
hold(allH(:), 'on');

%% Some settings
offset   = 0;
numChr   = 22;
tickLoc  = zeros(numChr,1);
sizeData = 30;

%% Plot the first set of p values
offset_chr = zeros(numChr,1);
ax1_ns_points = cell(numChr, 1);
ax1_si_points = cell(numChr, 1);
for chr = 1:numChr
    % Find locations to plot - non significant ones
    try
        locs = Chr == chr & logpVals1 <= GWASThresh;
    
        % Plot
        if logical(mod(chr,2))
            ax1_ns_points{chr} = scatter(allH(1), bpLoc(locs) + offset, logpVals1(locs), 'Marker', '.', 'MarkerEdgeColor', colEven_ns_ax1, 'SizeData', sizeData);
        else
            ax1_ns_points{chr} = scatter(allH(1), bpLoc(locs) + offset, logpVals1(locs), 'Marker', '.', 'MarkerEdgeColor', colOdd_ns_ax1,  'SizeData', sizeData);
        end
    end

    % Find locations to plot - significant ones
    try
        locs = Chr == chr & logpVals1 > GWASThresh;
    
        % Plot
        if logical(mod(chr,2))
            ax1_si_points{chr} = scatter(allH(1), bpLoc(locs) + offset, logpVals1(locs), 'Marker', '.', 'MarkerEdgeColor', colEven_ax1, 'SizeData', sizeData);
        else
            ax1_si_points{chr} = scatter(allH(1), bpLoc(locs) + offset, logpVals1(locs), 'Marker', '.', 'MarkerEdgeColor', colOdd_ax1,  'SizeData', sizeData);
        end
    end

    % Figure out where to place the tick
    locs = Chr == chr;
    tickLoc(chr) = offset + mean(bpLoc(locs));

    % Update offset to the last base pair
    offset_chr(chr) = offset;
    offset = offset + max(bpLoc(locs));
end

%% Plot second set of p values
offset  = 0;
ax2_ns_points = cell(numChr, 1);
ax2_si_points = cell(numChr, 1);

for chr = 1:numChr
    try
        % Find locations to plot - non significant ones
        locs = Chr == chr & abs(logpVals2) <= GWASThresh;
    
        % Plot
        if logical(mod(chr,2))
            ax2_ns_points{chr} = scatter(allH(2), bpLoc(locs) + offset, logpVals2(locs), 'Marker', '.', 'MarkerEdgeColor', colEven_ns_ax2, 'SizeData', sizeData);
        else
            ax2_ns_points{chr} = scatter(allH(2), bpLoc(locs) + offset, logpVals2(locs), 'Marker', '.', 'MarkerEdgeColor', colOdd_ns_ax2,  'SizeData', sizeData);
        end
    end

    try
        % Find locations to plot - significant ones
        locs = Chr == chr & abs(logpVals2) > GWASThresh;
    
        % Plot
        if logical(mod(chr,2))
            ax2_si_points{chr} = scatter(allH(2), bpLoc(locs) + offset, logpVals2(locs), 'Marker', '.', 'MarkerEdgeColor', colEven_ax2, 'SizeData', sizeData);
        else
            ax2_si_points{chr} = scatter(allH(2), bpLoc(locs) + offset, logpVals2(locs), 'Marker', '.', 'MarkerEdgeColor', colOdd_ax2,  'SizeData', sizeData);
        end
    end

    % Update offset to the last base pair
    locs = Chr == chr;
    offset = offset + max(bpLoc(locs));
end

%% Add GWAS line
GWASline{1} = plot(allH(1), [0, offset + max(bpLoc(Chr == numChr))], [GWASThresh,   GWASThresh], 'Color', col_thresh, 'LineStyle', ':', 'LineWidth', 2);
GWASline{2} = plot(allH(2), [0, offset + max(bpLoc(Chr == numChr))], [-GWASThresh, -GWASThresh], 'Color', col_thresh, 'LineStyle', ':', 'LineWidth', 2);

%% Adjust X axis settings
xlim(allH(1), [0, offset]);
xlim(allH(2), [0, offset]);

allH(1).XAxis.TickLength = [0 0];

allH(2).XAxis.Visible = 'off';

% For labeling chromosomes - gets in the way of title2; either move title2
% to the bottom of the figure or do not show chromosome labels
xticks(allH(1), tickLoc);
xticklabels(allH(1), num2str((1:numChr)'));
xtickangle(allH(1), 90);
allH(1).XAxis.FontSize = 8;

%% Adjust Y axis
ylim(allH(1), [ovMin ovMax+1]);
ylim(allH(2), [-ovMax-1 -ovMin]);

% ylim(allH(1), [ovMin ovMax+1]);
% ylim(allH(2), [-ovMax-1 -ovMin]);
% zoom(allH(2), 'reset');
% zoom(allH(2), 'off');

% ylim(allH(1), [ovMin max_ax1+1]);
% ylim(allH(2), [-max_ax2-1 -ovMin]);

% allH(1).YAxis.TickValues     = setdiff(sort([allH(1).YAxis.TickValues, ovMin, round(GWASThresh, 2)]), 0);
% allH(2).YAxis.TickValues     = setdiff(sort([allH(2).YAxis.TickValues, -ovMin, round(-GWASThresh, 2)]), 0);

if ~exist('tickOverride', 'var') || isempty(tickOverride)
    allH(1).YAxis.TickLabelsMode = 'auto';
    allH(2).YAxis.TickLabelsMode = 'auto';
else
    allH(1).YAxis.TickValues = tickOverride;
    allH(2).YAxis.TickValues = sort(-1 .* tickOverride);
    allH(1).YAxis.TickLabelsMode = 'auto';
    allH(2).YAxis.TickLabelsMode = 'auto';
end
allH(2).YAxis.TickLabels     = abs(allH(2).YAxis.TickValues);

allH(1).YAxis.FontSize       = 8;
allH(2).YAxis.FontSize       = 8;

ylabel(allH(1), '-log_{10} \itp\rm Wald test', 'Interpreter', 'tex', 'FontSize', 7);
ylabel(allH(2), '-log_{10} \itp\rm Main effect', 'Interpreter', 'tex', 'FontSize', 7);

%% Put a title, if user wants
if doTitle1
    t = title(allH(1), strTitle1, 'FontSize', 11);
    t.Position(2) = allH(1).YLim(2) - allH(1).YLim(2)*0.15;
end

if doTitle2
    title(allH(2), strTitle2, 'FontSize', 11);
end

%% Make selected markers promiments
if exist('prominentMarkers', 'var') && ~isempty(prominentMarkers)
    count = 1;
    allPoints_txt = cell(1,1);
    allPoints     = cell(1,1);
    for chr = 1:length(prominentMarkers.Chr)
        % Plot
        % if logical(mod(prominentMarkers.Chr(chr), 2))
            allPoints{chr} = scatter(allH(1), prominentMarkers.BP(:,chr) + offset_chr(prominentMarkers.Chr(chr)), prominentMarkers.logp(:,chr), 'Marker', 'o', 'MarkerEdgeColor', col_scheme(count,:), 'SizeData', 50, 'LineWidth', 1.25);
        % else
            % allPoints{chr} = scatter(allH(1), prominentMarkers.BP(:,chr) + offset_chr(prominentMarkers.Chr(chr)), prominentMarkers.logp(:,chr), 'Marker', 'o', 'MarkerEdgeColor', colOdd,  'SizeData', 50, 'LineWidth', 1.25);
        % end

        % Put a text next to it
        for tt = 1:length(prominentMarkers.rsID(:,chr))
            allPoints_txt{chr,tt} = text(allH(1), prominentMarkers.BP(tt,chr) + offset_chr(prominentMarkers.Chr(chr)), prominentMarkers.logp(tt,chr), prominentMarkers.rsID(tt,chr), 'FontSize', 6, 'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left', 'FontWeight', 'bold', 'Color', col_scheme(count,:));
        end
        count = count + 1;
    end

end
end