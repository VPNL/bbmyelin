%% Fig. S11a-d: oligodendrocyte-lineage cell density vs. CONTINUOUS age (0-6 months)
% Replaces the categorical Age_group analysis/plots of FigS8a.m, FigS8b.m, FigS8cd.m (left untouched).
%   a) Olig2+ density by layer (deep, middle, superficial)           data: FigS8a.csv
%   b) BCAS1+ density by region, stellate (preOL) and ensheathing (newOL)   data: FigS8_b.csv
%   c) BCAS1+ stellate density by region within deep / middle / superficial layers   data: FigS8_cd.csv
%   d) BCAS1+ ensheathing density by region within deep / middle / superficial layers  data: FigS8_cd.csv
%
% Plots: dots = slide-level means (age in months); lines = linear mixed-model fit per group
% (density ~ age + (1|slide), REML) with 95% CI band.
% Olig2 (a) is averaged to one value per slide x region x layer before fitting, so ROIs of one slide
% are not treated as independent observations.
% Stats (same models as Table S4): LMM (REML) with a random intercept per slide, age continuous:
%   a) Olig2     ~ Region*Age*Layer + (1|Slide)
%   b) BCAS1     ~ Region*Age + (1|Slide)           (stellate and ensheathing fit separately)
%   c,d) BCAS1   ~ Region*Age*Layer + (1|Slide)     (stellate and ensheathing fit separately)
% Only slides from 0-6 months are analysed (AGE_MAX).
%
% Outputs: FigS11_oligodendrocytes_continuousAge.(png|pdf|svg), FigS11_stats.txt, FigS11_stats.csv
% MATLAB R2024b (Statistics Toolbox).

clear; close all; clc;
lme_dump([], '', 'FigS11');   % start a fresh <prefix>_LMM_displays.txt

%% ---------- Settings ----------
AGE_MAX      = 6;                                   % months
REGIONS      = {'Calc', 'FG', 'CoS'};
REG_COLORS   = [0.60 0.20 0.80; 1.00 0.40 0.70; 0.20 0.80 0.40];     % Calc purple, FG pink, CoS green
LAYERS       = {'deep', 'middle', 'superficial'};
LAYER_TTL    = {'Deep (L5/6)', 'Middle (L4)', 'Superficial (L1-3)'};
LAYER_COLORS = [0.10 0.25 0.40; 0.15 0.60 0.65; 0.55 0.85 0.80];      % deep dark blue, middle teal, superficial light teal
TICKS        = 0:1:6;

%% ---------- Load ----------
A = readtable('FigS8a.csv', 'TextType', 'string');
A = A(:, {'Slide_number', 'Olig2_density_mm2', 'Region', 'Age', 'Layer'});
A.Slide_number = string(A.Slide_number);
A.Layer = lower(A.Layer);
A.y = A.Olig2_density_mm2;

B = readtable('FigS8_b.csv', 'TextType', 'string');
B = B(:, {'Slide_number', 'BCAS1_density_mm2', 'Region', 'Age', 'morphology'});
B.y = B.BCAS1_density_mm2; B.Layer = repmat("all", height(B), 1);

C = readtable('FigS8_cd.csv', 'TextType', 'string');
C = C(:, {'Slide_number', 'BCAS1_density_mm2', 'Region', 'Age', 'Layer', 'morphology'});
C.y = C.BCAS1_density_mm2;

A = prep(A, AGE_MAX); B = prep(B, AGE_MAX); C = prep(C, AGE_MAX);
nROI = height(A);
A = groupsummary(A, {'Slide_ID', 'Age', 'Region', 'Layer'}, 'mean', 'y');   % one value per slide x region x layer
A.y = A.mean_y; A.Slide_ID = removecats(A.Slide_ID);
fprintf('a) %d ROIs -> %d slide x region x layer means (%d slides) | b) %d rows (%d slides) | c,d) %d rows (%d slides)\n', ...
    nROI, height(A), numel(categories(A.Slide_ID)), height(B), numel(categories(B.Slide_ID)), height(C), numel(categories(C.Slide_ID)));

%% ---------- Statistics ----------
stats = table(); txt = '';
[stats, txt] = runModel(A, 'y ~ Region*Age*Layer + (1|Slide_ID)', 'Fig. S11a: Olig2 density', stats, txt);
% main-text model: Olig2 ~ Region*Age, one value per slide x region (layers averaged)
Am = groupsummary(A, {'Slide_ID', 'Age', 'Region'}, 'mean', 'y');
Am.y = Am.mean_y; Am.Slide_ID = removecats(Am.Slide_ID);
[stats, txt] = runModel(Am, 'y ~ Region*Age + (1|Slide_ID)', 'Fig. S11a (main-text model): Olig2 density, slide x region means', stats, txt);
for m = ["stellate", "ensheathing"]
    [stats, txt] = runModel(B(B.morphology == m, :), 'y ~ Region*Age + (1|Slide_ID)', sprintf('Fig. S11b: BCAS1 %s density', m), stats, txt);
end
[stats, txt] = runModel(C(C.morphology == "stellate", :), 'y ~ Region*Age*Layer + (1|Slide_ID)', 'Fig. S11c: BCAS1 stellate density', stats, txt);
[stats, txt] = runModel(C(C.morphology == "ensheathing", :), 'y ~ Region*Age*Layer + (1|Slide_ID)', 'Fig. S11d: BCAS1 ensheathing density', stats, txt);
fprintf('%s', txt);
fid = fopen('FigS11_stats.txt', 'w'); fprintf(fid, '%s', txt); fclose(fid);
writetable(stats, 'FigS11_stats.csv');

%% ---------- Figure ----------
fig = figure('Color', 'w', 'Position', [50 50 1500 1250], 'InvertHardcopy', 'off');
try theme(fig, 'light'); catch, end %#ok<NOCOM>
tl = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% a) Olig2 by layer
ax = nexttile(tl); hold(ax, 'on'); styleAx(ax); h = gobjects(1, 3);
for li = 1:3
    S = A(A.Layer == LAYERS{li}, :);
    h(li) = groupPlot(ax, S, LAYER_COLORS(li, :));
end
decorate(ax, TICKS, AGE_MAX, 'Olig2+ density (cells/mm^2)', 'Fig. S11a: Olig2+ cells');
legend(ax, h, {'Deep', 'Middle', 'Superficial'}, 'Location', 'northeast', 'Box', 'off', 'TextColor', 'k', 'FontSize', 9);

% b) BCAS1 by region (stellate | ensheathing)
panelLetter = 'cd';
mor = {'stellate', 'ensheathing'}; morTtl = {'Stellate (preOL)', 'Ensheathing (newOL)'};
for mi = 1:2
    ax = nexttile(tl); hold(ax, 'on'); styleAx(ax); h = gobjects(1, 3);
    for ri = 1:3
        S = B(B.morphology == mor{mi} & B.Region == REGIONS{ri}, :);
        h(ri) = groupPlot(ax, S, REG_COLORS(ri, :));
    end
    decorate(ax, TICKS, AGE_MAX, 'BCAS1+ density (cells/mm^2)', sprintf('Fig. S11b: %s', morTtl{mi}));
    legend(ax, h, REGIONS, 'Location', 'northwest', 'Box', 'off', 'TextColor', 'k', 'FontSize', 9);
end

% c, d) BCAS1 by region within layers
for mi = 1:2
    ymax = 1.15 * max(C.y(C.morphology == mor{mi}));
    for li = 1:3
        ax = nexttile(tl); hold(ax, 'on'); styleAx(ax); h = gobjects(1, 3);
        for ri = 1:3
            S = C(C.morphology == mor{mi} & C.Layer == LAYERS{li} & C.Region == REGIONS{ri}, :);
            h(ri) = groupPlot(ax, S, REG_COLORS(ri, :));
        end
        decorate(ax, TICKS, AGE_MAX, 'BCAS1+ density (cells/mm^2)', sprintf('Fig. S11%s: %s, %s', panelLetter(mi), morTtl{mi}, LAYER_TTL{li}));
        ylim(ax, [0 ymax]);
        legend(ax, h, REGIONS, 'Location', 'northwest', 'Box', 'off', 'TextColor', 'k', 'FontSize', 9);
    end
end
exportgraphics(fig, 'FigS11_oligodendrocytes_continuousAge.png', 'Resolution', 300);
exportgraphics(fig, 'FigS11_oligodendrocytes_continuousAge.pdf', 'ContentType', 'vector');
try saveas(fig, 'FigS11_oligodendrocytes_continuousAge.svg'); catch ME, warning('SVG export failed: %s', ME.message); end
fprintf('\n=== Outputs written to %s ===\n', pwd);

%% ====================== Local functions ======================
function T = prep(T, ageMax)
    % age from the slide label when present (e.g. '1.5mo_150'); drop >ageMax and missing slides
    T = T(~ismissing(T.Slide_number) & ~isnan(T.Age) & ~isnan(T.y), :);
    tok = regexp(T.Slide_number, '^([\d\.]+)mo_', 'tokens', 'once');
    for i = 1:height(T)
        if ~isempty(tok{i}), T.Age(i) = str2double(tok{i}{1}); end
    end
    T = T(T.Age <= ageMax, :);
    T.Region   = categorical(string(T.Region), {'Calc', 'FG', 'CoS'});
    T.Layer    = categorical(string(T.Layer));
    T.Slide_ID = categorical(string(T.Age) + "_" + T.Slide_number);
    T.Slide_ID = removecats(T.Slide_ID);
end

function [stats, txt] = runModel(D, formula, label, stats, txt)
    lme = fitlme(D, formula, 'FitMethod', 'REML');
    lme_dump(lme, label, 'FigS11');
    an = anova(lme);
    txt = [txt, sprintf('%s\n  %s\n  N=%d observations, %d slides, R^2=%.2f\n', label, formula, lme.NumObservations, ...
        numel(categories(removecats(D.Slide_ID))), lme.Rsquared.Ordinary)];
    for k = 2:height(an)    % skip (Intercept)
        txt = [txt, sprintf('  %-22s F(%d,%d)=%.2f, p=%.4f\n', an.Term{k}, an.DF1(k), an.DF2(k), an.FStat(k), an.pValue(k))]; %#ok<AGROW>
        stats = [stats; table(string(label), string(an.Term{k}), an.FStat(k), an.DF1(k), an.DF2(k), an.pValue(k), lme.Rsquared.Ordinary, ...
            lme.NumObservations, numel(categories(removecats(D.Slide_ID))), ...
            'VariableNames', {'Panel', 'Term', 'F', 'DF1', 'DF2', 'p', 'R2', 'N', 'NSlides'})]; %#ok<AGROW>
    end
    txt = [txt, newline];
end

function h = groupPlot(ax, S, col)
    % dots = slide-level means; line + 95% CI = LMM fit density ~ age + (1|slide)
    G = groupsummary(S, {'Slide_ID', 'Age'}, 'mean', 'y');
    h = scatter(ax, G.Age, G.mean_y, 36, col, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.5);
    if numel(unique(S.Age)) < 2, return; end
    try
        lme = fitlme(S, 'y ~ Age + (1|Slide_ID)', 'FitMethod', 'REML');
        tg = table(linspace(min(S.Age), max(S.Age), 100)', 'VariableNames', {'Age'});
        tg.Slide_ID = repmat(S.Slide_ID(1), height(tg), 1);
        [yh, ci] = predict(lme, tg, 'Conditional', false);
        fill(ax, [tg.Age; flipud(tg.Age)], [ci(:, 1); flipud(ci(:, 2))], col, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(ax, tg.Age, yh, '-', 'Color', col, 'LineWidth', 2, 'HandleVisibility', 'off');
    catch ME
        warning('Fit failed: %s', ME.message);
    end
end

function styleAx(ax)
    set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'Box', 'off', 'TickDir', 'out', 'FontSize', 10);
end

function decorate(ax, ticks, ageMax, ylab, ttl)
    set(ax, 'XTick', ticks, 'XLim', [-0.3 ageMax + 0.3]);
    xlabel(ax, 'Age (months)', 'Color', 'k'); ylabel(ax, ylab, 'Color', 'k');
    title(ax, ttl, 'FontWeight', 'normal', 'Color', 'k');
end
