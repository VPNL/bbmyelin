%% Fig. S15c -- R1, MBP and MAP2 across cortical depth (10% bins), 4 x 3 grid
%
% Rows    : 1.5 months, 5 months, 9 years, 25 years      Columns : R1, MBP, MAP2
% (set TRANSPOSE = false for 3 rows x 4 columns)
% Cortical depth (10% bins) runs top to bottom (0% = pial surface at the top,
% 100% = gray:white boundary at the bottom); the measurement axis runs along the top
% of each graph: R1 0-2.5 s^-1, MBP 0-70 %, MAP2 0-70 %.
% Bars = mean of the ROIs in each 10% bin (Calc and CoS pooled), error bars = SEM
% (no error bar when a bin has < 2 ROIs).
% Values outside an axis range are cut off by the axes.
%
% Input : grant_correlation_for_MBP-MAP2.csv (same folder; same file as Fig. 4)
% Output: FigS15c_depth_profiles.(png|pdf|svg), FigS15c_binned_means.csv

clear; close all; clc;

%% ---------- Settings ----------
filePath  = 'grant_correlation_for_MBP-MAP2.csv';
TRANSPOSE = true;
ids       = [1 2 3 4];
labels    = {'1.5 months', '5 months', '9 years', '25 years'};
measures  = {'R1', 'MBP', 'MAP2'};
axLabels  = {'R_1 (s^{-1})', 'MBP coverage (%)', 'MAP2 coverage (%)'};
axLims    = {[0 2.5], [0 70], [0 70]};
axTicks   = {0:0.5:2.5, 0:10:70, 0:10:70};
colors    = [0.05 0.25 0.60;      % R1   dark blue
             0.35 0.70 0.95;      % MBP  light blue
             0.20 0.70 0.35];     % MAP2 green
centers   = 5:10:95;

%% ---------- Load ----------
T = readtable(filePath);
T = T(:, {'Region', 'ID', 'Age', 'R1', 'MBP', 'MAP2', 'depth'});
T.Region = string(T.Region);
T.center = T.depth - 5;                 % 'depth' is the upper edge of a 10% bin: 10 -> 5%, ..., 100 -> 95%

%% ---------- Figure ----------
nM = numel(measures);  nB = numel(ids);
if TRANSPOSE, nr = nB; nc = nM; else, nr = nM; nc = nB; end
fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [50 50 300 * nc + 80 270 * nr + 60]);
try, theme(fig, 'light'); catch, end %#ok<NOCOM>
tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
rows = {};
for m = 1:nM
    for b = 1:nB
        if TRANSPOSE, tIdx = (b - 1) * nc + m; else, tIdx = (m - 1) * nc + b; end
        ax = nexttile(tl, tIdx);  hold(ax, 'on');
        Tb = T(T.ID == ids(b), :);
        y = Tb.(measures{m});
        ok = ~isnan(y);
        mu = nan(size(centers));  se = nan(size(centers));  n = zeros(size(centers));
        for k = 1:numel(centers)
            v = y(ok & Tb.center == centers(k));
            n(k) = numel(v);
            if n(k) >= 1, mu(k) = mean(v); end
            if n(k) >= 2, se(k) = std(v) / sqrt(n(k)); end
            rows(end+1, :) = {measures{m}, labels{b}, centers(k), n(k), mu(k), se(k)}; %#ok<SAGROW>
        end
        hB = barh(ax, centers, mu, 0.85, 'FaceColor', colors(m, :), 'EdgeColor', 'none');
        hE = errorbar(ax, mu, centers, se, se, 'horizontal', 'Color', 'k', 'LineWidth', 1.2, ...
            'CapSize', 3, 'LineStyle', 'none');
        set(ax, 'YDir', 'reverse', 'XAxisLocation', 'top', 'YLim', [0 100], 'YTick', 0:20:100, ...
            'XLim', axLims{m}, 'XTick', axTicks{m});
        xlabel(ax, axLabels{m});
        if (TRANSPOSE && m == 1) || (~TRANSPOSE && b == 1), ylabel(ax, 'Cortical depth (%)'); end
        text(ax, 0.97, 0.97, labels{b}, 'Units', 'normalized', 'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'top', 'FontWeight', 'bold', 'FontSize', 12, 'Color', 'k');
        lg = legend(ax, [hB hE], {'Mean', '\pm SEM'}, 'Location', 'southeast', ...
            'Box', 'off', 'TextColor', 'k', 'FontSize', 9);
        lg.ItemTokenSize = [14 8];
        set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'Box', 'off', 'FontSize', 12, 'LineWidth', 1);
        ax.XLabel.Color = 'k';  ax.YLabel.Color = 'k';
    end
end

writetable(cell2table(rows, 'VariableNames', {'Measure', 'Brain', 'DepthBinCenter', 'nROIs', 'Mean', 'SEM'}), ...
    'FigS15c_binned_means.csv');

set(fig, 'InvertHardcopy', 'off');
base = 'FigS15c_depth_profiles';
exportgraphics(fig, [base '.png'], 'Resolution', 300, 'BackgroundColor', 'w');
exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'w');
try
    print(fig, [base '.svg'], '-dsvg');
catch ME
    warning('SVG export failed (%s). Use the PDF instead.', ME.message);
end
fprintf('Done. Outputs written to %s\n', pwd);
