%% Get data
workDir = '/Applications/Projects/2025-01-28_FEMA-unstructured/2025-09-04_results';
outDir  = '/Users/praveshp/Library/CloudStorage/OneDrive-UniversitetetiOslo/Papers/2024-05-22_FEMA-GWAS/2025-09-04_Figures/sig2mat';

if ~exist(outDir, 'dir')
    mkdir(outDir);
end

load(fullfile(workDir, 'FEMA_fit_estimates.mat'));

%% Plot
phenNames = {'Height', 'Weight', 'BMI'};
for phen = 1:3
    fig  = figure('Units', 'centimeters', 'Position', [10 10 18 5.5]);
    allH = tight_subplot(1, 3, [0 0], [0.08 0.08], [0.02 0.0]);
    for ii = 1:3
        imagesc(allH(ii), squeeze(reusableVars.sig2mat_normalized(:,:,ii,phen)));
        colormap(allH(ii), 'hot');
        axis(allH(ii), 'square');
        axis(allH(ii), 'xy');
        clim(allH(ii), [0 1]);
    
        % Label
        for i1 = 1:6
            for i2 = 1:i1
                if ii == 2
                    text(allH(ii), i1, i2, num2str(reusableVars.sig2mat_normalized(i1,i2,ii,phen), '%.2f'), ...
                         'FontSize', 6.5, 'HorizontalAlignment', 'center', 'Color', [0 0 0], 'FontWeight', 'bold', ...
                         'BackgroundColor', [1 1 1 0.2]);
                else
                    text(allH(ii), i1, i2, num2str(reusableVars.sig2mat_normalized(i1,i2,ii,phen), '%.2f'), ...
                         'FontSize', 6.5, 'HorizontalAlignment', 'center', 'Color', [1 1 1], 'FontWeight', 'bold');
                end
            end
        end
    
        % Axes
        xticks(allH(ii), 1:6);
        yticks(allH(ii), 1:6);
        xticklabels(allH(ii), {'birth', '6w', '3m', '6m', '8m', '12m'});
        yticklabels(allH(ii), {'birth', '6w', '3m', '6m', '8m', '12m'});
        xtickangle(allH(ii), 0);
        ytickangle(allH(ii), 0);
        allH(ii).XAxis.TickLength = [0 0];
        allH(ii).YAxis.TickLength = [0 0];
        allH(ii).XAxis.FontSize   = 8;
        allH(ii).YAxis.FontSize   = 8;
    end
    
    % Title
    title(allH(1), 'Family effect');
    title(allH(2), 'Additive genetic effect');
    title(allH(3), 'Subject effect and noise');

    % Save
    print(fullfile(outDir, [phenNames{phen}, '_normalized_sig2mat', '.png']), '-dpng', '-r900');
    print(fullfile(outDir, [phenNames{phen}, '_normalized_sig2mat', '.svg']), '-dsvg');
    close(fig);
end

% Just the colorbar
fig  = figure('Units', 'centimeters', 'Position', [10 10 18 5.5]);
allH = tight_subplot(1, 3, [0 0], [0.08 0.08], [0.02 0.0]);
for ii = 1:3
    im(ii) = imagesc(allH(ii), squeeze(reusableVars.sig2mat_normalized(:,:,ii,phen)));
    colormap(allH(ii), 'hot');
    axis(allH(ii), 'square');
    axis(allH(ii), 'xy');
    clim(allH(ii), [0 1]);
    im(ii).Visible = 'off';
end
set(allH(:), 'visible', 'off');

% Common colorbar
cb              = colorbar(allH(1), 'southoutside');
cb.Position(1)  = allH(1).Position(1);
% cb.Position(2)  = cb.Position(2) - 0.12;
cb.Position(3)  = allH(1).Position(3) * 3 - 0.02; % + 0.04 * 2;
cb.Position(4)  = cb.Position(4) * 2;
cb.Box          = 'off';
cb.Label.String = 'Decomposition of within and between timepoint correlations';
cb.Label.FontSize = 10;
cb.Label.FontWeight = 'bold';

% Save
print(fullfile(outDir, 'Colorbar.png'), '-dpng', '-r900');
print(fullfile(outDir, 'Colorbar.svg'), '-dsvg');
close(fig);