%% Fig. S7: myelin (MBP) coverage across ages for individual ROIs, by region and layer
% Replicates the S7 figure: 3 rows (regions) x 4 columns (whole cortex, deep L5/6, middle L4,
% superficial L1-3). Each dot is one ROI/section; boxes show the median and interquartile range,
% whiskers show the full range of the non-outlier data (1.5 x IQR).
%   Rows   : Calc (purple), FG (pink), CoS (green)
%   Whole cortex: Fig1_bc.csv   |   Layers: Fig1_d.csv   (same data as Fig. 1b-d)
%   Ages (months) 0, 1, 1.5, 4, 5, 6, 24, 108, 300 are shown as equally spaced categories.
% Outputs: FigS7_myelin_across_samples.(png|pdf|svg), FigS7_group_sizes.csv
% MATLAB R2024b (Statistics Toolbox).

clear; close all; clc;

%% ---------- Settings ----------
REGIONS = {'Calc', 'FG', 'CoS'};
COLORS  = [0.60 0.20 0.80; 1.00 0.40 0.70; 0.20 0.80 0.40];     % Calc purple, FG pink, CoS green
COLS    = {'Whole cortex', 'deep', 'middle', 'superficial'};
COLTTL  = {'Whole Cortex', 'Deep (L5/6)', 'Middle (L4)', 'Superficial (L1-3)'};
AGES    = [0 1 1.5 4 5 6 24 108 300];
AGELAB  = {'0 months', '1 month', '1.5 months', '4 months', '5 months', '6 months', '2 years', '9 years', '25 years'};
YLIM    = [0 80];

%% ---------- Load ----------
bc = readtable('Fig1_bc.csv', 'TextType', 'string');
bc = bc(:, {'MBP_coverage', 'Region', 'Age'});
bc.Layer = repmat("Whole cortex", height(bc), 1);
dd = readtable('Fig1_d.csv', 'TextType', 'string');
dd = dd(:, {'MBP_coverage', 'Region', 'Age', 'Layer'});
T = [bc; dd];
T = T(~isnan(T.MBP_coverage) & ~isnan(T.Age), :);
[tf, T.AgeIdx] = ismember(T.Age, AGES);
assert(all(tf), 'Unexpected age values in the data.');
fprintf('ROIs: whole cortex %d, layer measurements %d\n', height(bc), height(dd));

%% ---------- Figure ----------
fig = figure('Color', 'w', 'Position', [50 50 1500 1050], 'InvertHardcopy', 'off');
try theme(fig, 'light'); catch, end %#ok<NOCOM>
tl = tiledlayout(fig, 3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
rng(1);
sizes = table();
for ri = 1:3
    for ci = 1:4
        ax = nexttile(tl); hold(ax, 'on');
        S = T(T.Region == REGIONS{ri} & T.Layer == COLS{ci}, :);
        hb = boxchart(ax, S.AgeIdx, S.MBP_coverage, 'BoxFaceColor', COLORS(ri, :), 'BoxFaceAlpha', 0.9, ...
            'BoxEdgeColor', 'k', 'WhiskerLineColor', 'k', 'MarkerStyle', 'none', 'BoxWidth', 0.7, 'LineWidth', 1);
        hd = scatter(ax, S.AgeIdx + 0.18 * (rand(height(S), 1) - 0.5), S.MBP_coverage, 14, 'k', 'filled');
        set(ax, 'XLim', [0.4 numel(AGES) + 0.6], 'XTick', 1:numel(AGES), 'YLim', YLIM, 'YTick', 0:10:80, ...
            'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'Box', 'off', 'TickDir', 'out', 'FontSize', 10);
        if ri == 3
            set(ax, 'XTickLabel', AGELAB, 'XTickLabelRotation', 45);
        else
            set(ax, 'XTickLabel', []);
        end
        if ci > 1, set(ax, 'YTickLabel', []); end
        if ri == 1, title(ax, COLTTL{ci}, 'FontWeight', 'normal', 'Color', 'k'); end
        if ci == 1, ylabel(ax, sprintf('%s: MBP coverage (%%)', REGIONS{ri}), 'Color', 'k'); end
        legend(ax, [hb, hd], {sprintf('%s (median, IQR)', REGIONS{ri}), 'ROI'}, 'Location', 'northwest', 'Box', 'off', 'TextColor', 'k', 'FontSize', 9);
        for ai = 1:numel(AGES)
            sizes = [sizes; table(string(REGIONS{ri}), string(COLS{ci}), AGES(ai), sum(S.AgeIdx == ai), ...
                'VariableNames', {'Region', 'Layer', 'Age_months', 'N_ROIs'})]; %#ok<AGROW>
        end
    end
end
xlabel(tl, 'Age', 'Color', 'k', 'FontSize', 12);
writetable(sizes, 'FigS7_group_sizes.csv');
exportgraphics(fig, 'FigS7_myelin_across_samples.png', 'Resolution', 300);
exportgraphics(fig, 'FigS7_myelin_across_samples.pdf', 'ContentType', 'vector');
try saveas(fig, 'FigS7_myelin_across_samples.svg'); catch ME, warning('SVG export failed: %s', ME.message); end
fprintf('\n=== Outputs written to %s ===\n', pwd);
