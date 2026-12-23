%% Fig. S13: BCAS1 coverage across individual brain samples (IHC profile coverage by layer and age)
% Replicates the S13 figure: 3 rows (IHC profile) x 3 columns (layer), all three regions pooled.
%   Rows   : BCAS1+ only | BCAS1+/MBP+ (colocalized) | MBP+ only
%   Columns: deep (L5/6) | middle (L4) | superficial (L1-3)
%   y      : coverage (% of layer area); each dot = one section (image x layer); outliers beyond
%            1.5 x IQR can optionally be removed (OUTLIER_IQR; default 0 = keep all values);
%            boxes = median and interquartile range, whiskers = non-outlier range (1.5 x IQR).
%   x      : age categories 0, 1, 1.5, 4, 5, 6 months, 2, 9, 25 years (equally spaced).
% Data: colocalization.xlsx (one row per image x layer x IHC profile; same cleaning as
%       Fig2fg_colocalization.m). The 9-year group is coded 180 in the spreadsheet (= 15 years);
%       9 years = 108 months is used here.
% Outputs: FigS13_BCAS1_across_samples.(png|pdf|svg), FigS13_group_sizes.csv
% MATLAB R2024b (Statistics Toolbox).

clear; close all; clc;

%% ---------- Settings ----------
DATA_FILE    = 'colocalization.xlsx';
LAYERS       = {'deep', 'middle', 'superficial'};
LAYER_TTL    = {'Deep (L5/6)', 'Middle (L4)', 'Superficial (L1-3)'};
PROFILES     = {'BCAS1_Only', 'Colocalized', 'MBP_Only'};
PROFILE_LAB  = {'BCAS1+ only', 'BCAS1+/MBP+', 'MBP+ only'};
PROFILE_COLS = [0.74 0.89 0.64;    % BCAS1+ only  - light green
                0.25 0.67 0.32;    % BCAS1+/MBP+  - green
                0.04 0.34 0.15];   % MBP+ only    - dark green
AGES   = [0 1 1.5 4 5 6 24 108 300];
AGELAB = {'0 months', '1 month', '1.5 months', '4 months', '5 months', '6 months', '2 years', '9 years', '25 years'};
AGE_MAP = containers.Map({'a_0mo-1.5mo', 'b_4-6mo', 'c_2yo', 'd_9yo', 'e_25yo'}, {[], [], 24, 108, 300});
YLIM = [0 80];
OUTLIER_IQR = 0;     % 0 = keep all values (outliers kept); set to 1.5 for the Tukey rule within each age x layer x profile

%% ---------- Load and clean (as in Fig2fg_colocalization.m) ----------
R = readtable(DATA_FILE, 'VariableNamingRule', 'preserve');
R = R(:, 1:13);
R.Properties.VariableNames = {'IHC', 'c1', 'c2', 'c3', 'PctArea', 'ImageID', 'Region', ...
    'AgeGroup', 'Age_mo', 'SlideNo', 'Layer', 'TotalIHCArea', 'PctOfIHC'};
R.IHC      = strtrim(string(R.IHC));
R.ImageID  = string(R.ImageID);
R.AgeGroup = string(R.AgeGroup);
R.Layer    = lower(strtrim(string(R.Layer)));
R.Layer(R.Layer == "superifical") = "superficial";          % typo in sheet
R = R(ismember(R.Layer, string(LAYERS)), :);                 % drop cortex, WM, L1-L6
R = R(ismember(R.IHC, [string(PROFILES), "BCAS1"]), :);
[~, ia] = unique(R(:, {'IHC', 'ImageID', 'Layer', 'PctArea', 'c1', 'c2'}), 'rows', 'stable');
R = R(ia, :);                                                % remove exact duplicate rows

% Two implausibly high BCAS1+ only values in the 1.5-month sample (47.4% and 43.5% of layer area,
% FG, superficial layer; all other 1.5-month values are < 4%) were judged incorrect: these two
% image x superficial-layer observations are excluded (all IHC profiles, coverage and composition).
EXCLUDE_IMAGES = ["MAX_09277024_1.5mo_LH_Slide150_DAPI_MBP-594_BCAS1-647_Fus", ...
                  "MAX_09277024_1.5mo_LH_Slide191_DAPI_MBP-594_BCAS1-647_MFS"];
nExcl = sum(ismember(R.ImageID, EXCLUDE_IMAGES) & R.Layer == "superficial");
R = R(~(ismember(R.ImageID, EXCLUDE_IMAGES) & R.Layer == "superficial"), :);
fprintf('Excluded %d rows (2 incorrect image x superficial-layer observations at 1.5 months)\n', nExcl);
for i = 1:height(R)
    v = AGE_MAP(char(R.AgeGroup(i)));
    if ~isempty(v), R.Age_mo(i) = v; end
end

%% ---------- One row per image x layer ----------
[G, imgID, layID] = findgroups(R.ImageID, R.Layer);
nG = max(G);
pct = nan(nG, 3); first = zeros(nG, 1);
for g = 1:nG
    idx = find(G == g);
    first(g) = idx(1);
    has = @(name) any(R.IHC(idx) == name);
    if has("BCAS1_Only") && has("Colocalized") && has("MBP_Only")
        pa = @(name) sum(R.PctArea(idx(R.IHC(idx) == name)));
        pct(g, :) = [pa("BCAS1_Only") pa("Colocalized") pa("MBP_Only")];
    end
end
I = table(R.Age_mo(first), layID, pct(:, 1), pct(:, 2), pct(:, 3), 'VariableNames', {'Age', 'Layer', 'P1', 'P2', 'P3'});
I = I(~isnan(I.P1), :);
[tf, I.AgeIdx] = ismember(I.Age, AGES);
assert(all(tf), 'Unexpected ages in the data: %s', mat2str(unique(I.Age(~tf))'));
fprintf('Sections (image x layer) with all three profiles: %d\n', height(I));

%% ---------- Figure ----------
fig = figure('Color', 'w', 'Position', [50 50 1300 1050], 'InvertHardcopy', 'off');
try theme(fig, 'light'); catch, end %#ok<NOCOM>
tl = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
rng(1);
sizes = table(); nRemoved = 0;
for pr = 1:3
    for li = 1:3
        ax = nexttile(tl); hold(ax, 'on');
        S = I(I.Layer == LAYERS{li}, :);
        y = S.(sprintf('P%d', pr));
        keep = true(size(y));
        if OUTLIER_IQR > 0
            for ai = 1:numel(AGES)
                m = S.AgeIdx == ai;
                if sum(m) >= 4
                    q = prctile(y(m), [25 75]); iq = q(2) - q(1);
                    if iq > 0, keep(m & (y < q(1) - OUTLIER_IQR * iq | y > q(2) + OUTLIER_IQR * iq)) = false; end
                end
            end
        end
        nRemoved = nRemoved + sum(~keep);
        S = S(keep, :); y = y(keep);
        hb = boxchart(ax, S.AgeIdx, y, 'BoxFaceColor', PROFILE_COLS(pr, :), 'BoxFaceAlpha', 0.9, ...
            'BoxEdgeColor', 'k', 'WhiskerLineColor', 'k', 'MarkerStyle', 'none', 'BoxWidth', 0.7, 'LineWidth', 1);
        hd = scatter(ax, S.AgeIdx + 0.18 * (rand(height(S), 1) - 0.5), y, 12, 'k', 'filled');
        set(ax, 'XLim', [0.4 numel(AGES) + 0.6], 'XTick', 1:numel(AGES), 'YLim', YLIM, 'YTick', 0:10:80, ...
            'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'Box', 'off', 'TickDir', 'out', 'FontSize', 10);
        if pr == 3, set(ax, 'XTickLabel', AGELAB, 'XTickLabelRotation', 45); else, set(ax, 'XTickLabel', []); end
        if li > 1, set(ax, 'YTickLabel', []); end
        if pr == 1, title(ax, LAYER_TTL{li}, 'FontWeight', 'normal', 'Color', 'k'); end
        if li == 1, ylabel(ax, sprintf('%s coverage (%%)', PROFILE_LAB{pr}), 'Color', 'k'); end
        legend(ax, [hb, hd], {sprintf('%s (median, IQR)', PROFILE_LAB{pr}), 'Section'}, 'Location', 'northwest', 'Box', 'off', 'TextColor', 'k', 'FontSize', 9);
        for ai = 1:numel(AGES)
            sizes = [sizes; table(string(PROFILE_LAB{pr}), string(LAYERS{li}), AGES(ai), sum(S.AgeIdx == ai), ...
                'VariableNames', {'Profile', 'Layer', 'Age_months', 'N_sections'})]; %#ok<AGROW>
        end
    end
end
xlabel(tl, 'Age', 'Color', 'k', 'FontSize', 12);
writetable(sizes, 'FigS13_group_sizes.csv');
fprintf('Outliers removed (Tukey, %.1f x IQR): %d of %d values\n', OUTLIER_IQR, nRemoved, 9 * height(I));
exportgraphics(fig, 'FigS13_BCAS1_across_samples.png', 'Resolution', 300);
exportgraphics(fig, 'FigS13_BCAS1_across_samples.pdf', 'ContentType', 'vector');
try saveas(fig, 'FigS13_BCAS1_across_samples.svg'); catch ME, warning('SVG export failed: %s', ME.message); end
fprintf('\n=== Outputs written to %s ===\n', pwd);
