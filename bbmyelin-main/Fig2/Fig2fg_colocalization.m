%% Fig2fg_colocalization.m
% Fig. 2F: BCAS1+ coverage (% of layer area) by layer and age
% Fig. 2G: stacked bars of IHC profile (BCAS1+ only / BCAS1+MBP+ / MBP+ only),
%          y = %Area column (% of layer area), one panel per layer,
%          AgeGroup (categorical) on the x-axis, 0-300 months
% Age is continuous (months) for 2F and categorical (AgeGroup) for 2G.
% 2G: outliers removed (Tukey rule); error bars = SEM, coloured like their bars.
% 2F: linear, exponential and logistic curves (one per layer, slide random
% intercept) are compared by AIC/BIC; only the best one is plotted, with 95% CI.
% Needs fitMixedCurve.m, predictMixedCurve.m, compareLayerModels.m (same folder).
%
% Input : colocalization.xlsx (one row per image x layer x IHC profile)
% Output: Fig2F_BCAS1_coverage_by_layer.(png|pdf|svg)
%         Fig2G_IHC_profile_stacked_by_layer.(png|pdf|svg)
%         Fig2FG_colocalization_stats.csv / .txt

clear; clc; close all;
lme_dump([], '', 'Fig2fg');   % start a fresh <prefix>_LMM_displays.txt

%% ---------------- Settings ----------------
DATA_FILE    = 'colocalization.xlsx';
MODEL_CRITERION = 'AIC';   % picks the plotted model: 'AIC' or 'BIC'
N_STARTS    = 3;           % starting points for the non-linear fits
AGE_MAX_F    = 300;    % months: Fig. 2F uses the whole age range (0-300 months)
AGE_MAX_G    = 300;    % months: Fig. 2G also uses the whole age range
OUTLIER_IQR = 1.5;    % Fig. 2G: drop values beyond Q1-k*IQR / Q3+k*IQR within each
                       % age group x layer x IHC profile (set to 0 to keep all)
GROUP_IDS    = {'a_0mo-1.5mo','b_4-6mo','c_2yo','d_9yo','e_25yo'};
GROUP_LAB    = {'0-1.5 mo','4-6 mo','2 y','9 y','25 y'};
LAYERS       = {'deep','middle','superficial'};
LAYER_COLORS = [0.62 0.43 0.00; 0.97 0.78 0.05; 1.00 0.93 0.55];
EDGE_COLORS  = [0.45 0.30 0.00; 0.80 0.62 0.00; 0.85 0.75 0.30];
PROFILES     = {'BCAS1_Only','Colocalized','MBP_Only'};
PROFILE_LAB  = {'BCAS1+ only','BCAS1+/MBP+','MBP+ only'};
PROFILE_COLS = [0.74 0.89 0.64;    % BCAS1+ only  - light green
                0.25 0.67 0.32;    % BCAS1+/MBP+  - green
                0.04 0.34 0.15];   % MBP+ only    - dark green
% Age (months) used for each age group. The 9-year group is coded 180 in the
% spreadsheet (= 15 years); 9 years = 108 months, which is used here.
% Age (months) from the sheet is used for the 0-6 month groups.
AGE_MAP = containers.Map({'a_0mo-1.5mo','b_4-6mo','c_2yo','d_9yo','e_25yo'}, ...
                         {[], [], 24, 108, 300});

%% ---------------- Load and clean ----------------
R = readtable(DATA_FILE, 'VariableNamingRule', 'preserve');
R = R(:, 1:13);
R.Properties.VariableNames = {'IHC','c1','c2','c3','PctArea','ImageID','Region', ...
    'AgeGroup','Age_mo','SlideNo','Layer','TotalIHCArea','PctOfIHC'};
R.IHC      = strtrim(string(R.IHC));
R.ImageID  = string(R.ImageID);
R.Region   = string(R.Region);
R.AgeGroup = string(R.AgeGroup);
R.Layer    = lower(strtrim(string(R.Layer)));
R.Layer(R.Layer == "superifical") = "superficial";       % typo in sheet
R = R(ismember(R.Layer, string(LAYERS)), :);              % drop cortex, WM, L1-L6
R = R(ismember(R.IHC, [string(PROFILES), "BCAS1"]), :);
[~, ia] = unique(R(:, {'IHC','ImageID','Layer','PctArea','c1','c2'}), 'rows', 'stable');
R = R(ia, :);                                             % remove exact duplicate rows

% Two implausibly high BCAS1+ only values in the 1.5-month sample (47.4% and 43.5% of layer area,
% FG, superficial layer; all other 1.5-month values are < 4%) were judged incorrect: these two
% image x superficial-layer observations are excluded (all IHC profiles, coverage and composition).
EXCLUDE_IMAGES = ["MAX_09277024_1.5mo_LH_Slide150_DAPI_MBP-594_BCAS1-647_Fus", ...
                  "MAX_09277024_1.5mo_LH_Slide191_DAPI_MBP-594_BCAS1-647_MFS"];
nExcl = sum(ismember(R.ImageID, EXCLUDE_IMAGES) & R.Layer == "superficial");
R = R(~(ismember(R.ImageID, EXCLUDE_IMAGES) & R.Layer == "superficial"), :);
fprintf('Excluded %d rows (2 incorrect image x superficial-layer observations at 1.5 months)\n', nExcl);

% age in months
for i = 1:height(R)
    v = AGE_MAP(char(R.AgeGroup(i)));
    if ~isempty(v), R.Age_mo(i) = v; end
end
R.Slide_ID = categorical(R.AgeGroup + "_" + string(R.SlideNo));
R.Layer    = categorical(R.Layer, LAYERS);
R.Region   = categorical(R.Region);
R.AgeGroup = categorical(R.AgeGroup, GROUP_IDS);

%% ---------------- One row per image x layer ----------------
[G, imgID] = findgroups(R.ImageID, string(R.Layer));
nG = max(G);
cov = nan(nG, 1); pct = nan(nG, 3); first = zeros(nG, 1);
for g = 1:nG
    idx = find(G == g);
    first(g) = idx(1);
    pa = @(name) sum(R.PctArea(idx(R.IHC(idx) == name)));
    has = @(name) any(R.IHC(idx) == name);
    % BCAS1+ coverage = BCAS1-only + colocalised (or the combined 'BCAS1' row)
    if has("BCAS1")
        cov(g) = pa("BCAS1");
    elseif has("BCAS1_Only") && has("Colocalized")
        cov(g) = pa("BCAS1_Only") + pa("Colocalized");
    end
    % composition needs all three profiles
    if has("BCAS1_Only") && has("Colocalized") && has("MBP_Only")
        a = [pa("BCAS1_Only") pa("Colocalized") pa("MBP_Only")];
        pct(g, :) = a;                 % % of layer area per IHC profile
    end
end
I = R(first, {'Slide_ID','Region','AgeGroup','Age_mo','Layer'});
I.ImageID = imgID; I.Coverage = cov;
I.P1 = pct(:,1); I.P2 = pct(:,2); I.P3 = pct(:,3);
fprintf('Image x layer observations: %d (coverage valid %d, composition valid %d)\n', ...
    height(I), sum(~isnan(I.Coverage)), sum(~isnan(I.P1)));

%% ---------------- Statistics ----------------
I = I(I.Age_mo <= max(AGE_MAX_F, AGE_MAX_G), :);
lines = strings(0, 1); rows = table();

C = I(~isnan(I.Coverage) & I.Age_mo <= AGE_MAX_F, :);
C.Age = C.Age_mo;
f = 'Coverage ~ Layer * Age + (1|Slide_ID)'; lab = 'Age continuous (months)';
lmeF = fitlme(C, f, 'FitMethod', 'REML');
lme_dump(lmeF, 'Fig 2F', 'Fig2fg');
[lines, rows] = addAnova(lines, rows, 'Fig 2F: BCAS1+ coverage, 0-300 months', lab, f, lmeF);
% regional differences (reported in the main text): region x layer x age
fR = 'Coverage ~ Region * Layer * Age + (1|Slide_ID)';
lmeFR = fitlme(C, fR, 'FitMethod', 'REML');
lme_dump(lmeFR, 'Regional check, Fig 2F', 'Fig2fg');
[lines, rows] = addAnova(lines, rows, 'Regional check, Fig 2F: BCAS1+ coverage with Region, 0-300 months', lab, fR, lmeFR);

% composition in long format (3 rows per image x layer)
V = I(~isnan(I.P1) & I.Age_mo <= AGE_MAX_G, :);
% remove outliers (Tukey rule) separately for each IHC profile, age group and layer
nOut = 0;
if OUTLIER_IQR > 0
    for pcol = {'P1', 'P2', 'P3'}
        x = V.(pcol{1});
        for lg = 1:numel(LAYERS)
            for ag = 1:numel(GROUP_IDS)
                mm = find(V.Layer == LAYERS{lg} & V.AgeGroup == GROUP_IDS{ag});
                if numel(mm) < 4, continue; end
                q = quantile(x(mm), [0.25 0.75]);
                lim = q + OUTLIER_IQR * (q(2) - q(1)) * [-1 1];
                bad = mm(x(mm) < lim(1) | x(mm) > lim(2));
                x(bad) = NaN;
                nOut = nOut + numel(bad);
            end
        end
        V.(pcol{1}) = x;
    end
end
fprintf('Fig. 2G: %d outlier values removed (Tukey, %.1f x IQR).\n', nOut, OUTLIER_IQR);
L = [V; V; V];
n = height(V);
L.PctArea = [V.P1; V.P2; V.P3];
L.Profile = categorical([repmat("BCAS1_only", n, 1); repmat("BCAS1_MBP", n, 1); repmat("MBP_only", n, 1)]);
L = L(~isnan(L.PctArea), :);
L.AgeCat = removecats(L.AgeGroup);
f = 'PctArea ~ Profile * Layer * AgeCat + (1|Slide_ID)';
lme = fitlme(L, f, 'FitMethod', 'REML');
lme_dump(lme, 'Fig 2G', 'Fig2fg');
[lines, rows] = addAnova(lines, rows, 'Fig 2G: IHC profile coverage (%Area), 0-300 months', ...
    'Age group (categorical)', f, lme);

disp(strjoin(lines, newline));
writetable(rows, 'Fig2FG_colocalization_stats.csv');
fid = fopen('Fig2FG_colocalization_stats.txt', 'w');
fprintf(fid, '%s\n', strjoin(lines, newline)); fclose(fid);

%% ---------------- Model comparison for 2F ----------------
[bestF, bestFName, cmpTbl, cmpTxt] = compareLayerModels(C.Age, C.Coverage, C.Slide_ID, ...
    double(C.Layer), 'BCAS1+ coverage by layer, 0-300 months', LAYERS, MODEL_CRITERION, N_STARTS);
writetable(cmpTbl, 'Fig2F_model_comparison.csv');
fid = fopen('Fig2F_model_comparison.txt', 'w'); fprintf(fid, '%s', cmpTxt); fclose(fid);

%% ---------------- Fig. 2F ----------------
fig = newFigure([100 100 700 520]);
ax = axes(fig); hold(ax, 'on'); %#ok<LAXES>
ages = unique(C.Age); offs = [-2 0 2];          % small dodge (months)
xs = linspace(0, max(ages), 50)';
for l = 1:numel(LAYERS)
    m = C.Layer == LAYERS{l};
    scatter(ax, C.Age(m) + offs(l), C.Coverage(m), 22, LAYER_COLORS(l,:), 'filled', ...
        'MarkerFaceAlpha', 0.6, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
    [yf, lo, hi] = predictMixedCurve(bestF, l, xs);
    if ~any(isnan(lo))                                % 95% CI band (delta method)
        fill(ax, [xs; flipud(xs)], [lo; flipud(hi)], LAYER_COLORS(l,:), 'FaceAlpha', 0.25, ...
            'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    plot(ax, xs, yf, '-', 'Color', EDGE_COLORS(l,:), 'LineWidth', 3);
end
xlabel(ax, 'Age (months)'); ylabel(ax, 'BCAS1+ coverage (% of layer area)');
title(ax, ['BCAS1+ coverage by layer (best fit: ' bestFName ')']);
xlim(ax, [-8 max(ages) + 8]); xticks(ax, [0 6 24 108 300]);
legend(ax, LAYERS, 'Location', 'northwest', 'Box', 'off', 'TextColor', 'k');
styleAxes(ax); hold(ax, 'off');
saveFigure(fig, 'Fig2F_BCAS1_coverage_by_layer');

%% ---------------- Fig. 2G ----------------
fig = newFigure([100 100 1200 460]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
axs = gobjects(1, 3);
for l = 1:numel(LAYERS)
    ax = nexttile(tl); axs(l) = ax;
    M = zeros(numel(GROUP_IDS), 3); SE = zeros(numel(GROUP_IDS), 3);
    for gI = 1:numel(GROUP_IDS)
        m = V.Layer == LAYERS{l} & V.AgeGroup == GROUP_IDS{gI};
        for k = 1:3
            v = V.(sprintf('P%d', k))(m);
            v = v(~isnan(v));
            if ~isempty(v)
                M(gI, k) = mean(v);
                if numel(v) > 1, SE(gI, k) = std(v) / sqrt(numel(v)); end
            end
        end
    end
    b = bar(ax, 1:numel(GROUP_IDS), M, 'stacked', 'BarWidth', 0.75);
    for k = 1:3
        b(k).FaceColor = PROFILE_COLS(k, :); b(k).EdgeColor = 'w';
    end
    hold(ax, 'on');                                  % SEM bars at the top of each stacked segment, same colour as the segment
    tops = cumsum(M, 2);
    for k = 1:3
        errorbar(ax, 1:numel(GROUP_IDS), tops(:, k), SE(:, k), 'Color', PROFILE_COLS(k, :), 'LineStyle', 'none', ...
            'LineWidth', 1.2, 'CapSize', 6, 'HandleVisibility', 'off');
    end
    hold(ax, 'off');
    set(ax, 'XTick', 1:numel(GROUP_IDS), 'XTickLabel', GROUP_LAB);
    title(ax, LAYERS{l});
    xlabel(ax, 'Age group');
    if l == 1, ylabel(ax, '% of layer area (%Area)'); end
    styleAxes(ax);
end
linkaxes(axs, 'y');
legend(axs(3), PROFILE_LAB, 'Location', 'eastoutside', 'Box', 'off', 'TextColor', 'k');
saveFigure(fig, 'Fig2G_IHC_profile_stacked_by_layer');

fprintf('\nDone. Figures and stats written to %s\n', pwd);

%% =============== local functions ===============
function [lines, rows] = addAnova(lines, rows, name, lab, f, lme)
    A = anova(lme);
    lines(end+1, 1) = sprintf('%s | %s | %s | R2=%.2f', name, lab, f, lme.Rsquared.Ordinary);
    for k = 1:height(A)
        lines(end+1, 1) = sprintf('   %-24s F(%d,%d)=%.2f, p=%s', ...
            char(A.Term(k)), A.DF1(k), A.DF2(k), A.FStat(k), fmtP(A.pValue(k))); %#ok<AGROW>
        rows = [rows; table(string(name), string(lab), string(A.Term(k)), A.DF1(k), ...
            A.DF2(k), A.FStat(k), A.pValue(k), lme.Rsquared.Ordinary, ...
            'VariableNames', {'Measure','AgeCoding','Term','DF1','DF2','F','p','R2'})]; %#ok<AGROW>
    end
end

function fig = newFigure(pos)
    fig = figure('Position', pos, 'Color', 'w');
    try, theme(fig, 'light'); catch, end %#ok<NOCOM>
end

function styleAxes(ax)
    set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'Box', 'off', ...
        'FontSize', 13, 'LineWidth', 1);
    ax.Title.Color = 'k'; ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k';
end

function saveFigure(fig, base)
    set(fig, 'Color', 'w', 'InvertHardcopy', 'off');
    exportgraphics(fig, [base '.png'], 'Resolution', 300, 'BackgroundColor', 'w');
    exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'w');
    try
        print(fig, [base '.svg'], '-dsvg');
    catch ME
        warning('SVG export failed (%s). Use the PDF instead.', ME.message);
    end
end

function s = fmtP(p)
    if p < 0.0001
        s = '<0.0001';
    else
        s = sprintf('%.4f', p);
    end
end
