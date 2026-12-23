%% Fig. 4b (all four brains) + Fig. S17 LMM statistics
% Fig. 4b: R1 vs MBP across ALL four postmortem brains (1.5 mo, 5 mo, 9 y, 25 y),
% LMM (ML) R1 ~ MBP + (1|ID). Dots are coloured by brain palette (same palettes as
% Fig. 4c/4d) and shaded by cortical depth (light = 0 %, dark = 120 %).
% No age filter is applied (the old script kept only Age > 6).
% Also fits the Fig. S17 models and the random-slope comparison.
%
% Input : grant_correlation_for_MBP-MAP2.csv
% Output: Fig4b_R1_vs_MBP_all_brains.(png|pdf|svg), Fig4b_S17_stats.txt, Fig4b_S17_coefs.csv
clear; close all; clc;

T = readtable('grant_correlation_for_MBP-MAP2.csv');
T = T(:, {'ID','Age','R1','MBP','MAP2','depth'});
T.ID = categorical(T.ID);

baseCols = [0.89 0.04 0.36; 0.95 0.20 0.20; 0.00 0.50 0.50; 0.20 0.65 0.95];
labels   = {'1.5 months','5 months','9 years','25 years'};
DEPTH_LIM = [0 120];

%% ---------- Models ----------
specs = { ...
    'Fig4b',   'R1 ~ MBP + (1|ID)'; ...
    'Fig4b_rs','R1 ~ MBP + (MBP|ID)'; ...
    'S17_MAP2','R1 ~ MAP2 + (1|ID)'; ...
    'S17a',    'R1 ~ MBP + MAP2 + (MAP2|ID)'; ...
    'S17b',    'R1 ~ MBP * MAP2 + (1|ID)'};
L = cell(size(specs,1),1);
fid = fopen('Fig4b_S17_stats.txt','w');
C = table();
for i = 1:size(specs,1)
    L{i} = fitlme(T, specs{i,2}, 'FitMethod','ML');
    tmp = coefTable_(L{i}.Coefficients);
    fprintf(fid, '=== %s: %s | N=%d | AIC=%.2f BIC=%.2f LL=%.2f ===\n', specs{i,1}, specs{i,2}, ...
        L{i}.NumObservations, L{i}.ModelCriterion.AIC, L{i}.ModelCriterion.BIC, L{i}.LogLikelihood);
    fprintf(fid, '%s\n', evalc('disp(tmp)'));
    fprintf(fid, '--- full model display ---\n%s\n', evalc('disp(L{i})'));
    tmp.Model = repmat(string(specs{i,1}), height(tmp), 1);
    C = [C; tmp]; %#ok<AGROW>
end
cmp = compare(L{1}, L{2});
fprintf(fid, '=== Likelihood-ratio test: random-slope vs random-intercept (Fig. 4b) ===\n');
fprintf(fid, '%s\n', evalc('disp(cmp)'));
fclose(fid);
writetable(C, 'Fig4b_S17_coefs.csv');
type Fig4b_S17_stats.txt

%% ---------- Plot Fig. 4b ----------
lme = L{1};
use = ~isnan(T.MBP) & ~isnan(T.R1);
fig = figure('Color','w','Units','pixels','Position',[100 100 560 520]);
try, theme(fig, 'light'); catch, end %#ok<NOCOM>
ax = axes(fig); hold(ax, 'on');

xg = linspace(min(T.MBP(use)), max(T.MBP(use)), 200)';
newT = table(xg, repmat(T.ID(find(use,1)), size(xg)), 'VariableNames', {'MBP','ID'});
[yh, yci] = predict(lme, newT, 'Conditional', false, 'Alpha', 0.05);
fill(ax, [xg; flipud(xg)], [yci(:,1); flipud(yci(:,2))], [0.5 0.5 0.5], ...
    'FaceAlpha', 0.20, 'EdgeColor','none', 'HandleVisibility','off');
hFit = plot(ax, xg, yh, 'k-', 'LineWidth', 2.2);
hCI = patch(ax, nan, nan, [0.5 0.5 0.5], 'FaceAlpha', 0.20, 'EdgeColor','none');

h = gobjects(4,1);
for b = 1:4
    idx = use & (double(T.ID) == b);
    pal = depthPalette(baseCols(b,:), 256);
    k = 1 + round(255 * min(max(T.depth(idx) - DEPTH_LIM(1), 0) / diff(DEPTH_LIM), 1));
    scatter(ax, T.MBP(idx), T.R1(idx), 60, pal(k,:), 'filled', ...
        'MarkerEdgeColor', baseCols(b,:)*0.55, 'LineWidth', 0.5, 'HandleVisibility','off');
    h(b) = scatter(ax, nan, nan, 60, baseCols(b,:), 'filled', 'MarkerEdgeColor', baseCols(b,:)*0.55);
end
legend(ax, [h; hFit; hCI], [labels, {'LMM fit (all samples)', '95% CI'}], 'Location','northwest', 'Box','off', 'TextColor','k');
set(ax, 'Color','w', 'XColor','k', 'YColor','k', 'FontSize',14, 'Box','off', 'TickDir','out');
xlabel(ax, 'MBP'); ylabel(ax, 'R_1 [s^{-1}]');
co = lme.Coefficients; r = strcmp(co.Name,'MBP');
title(ax, sprintf('LMM: \\beta=%.4f, t(%d)=%.2f, %s', co.Estimate(r), co.DF(r), co.tStat(r), fmtP(co.pValue(r))), ...
    'FontWeight','normal', 'FontSize',12, 'Color','k');

base = 'Fig4b_R1_vs_MBP_all_brains';
exportgraphics(fig, [base '.png'], 'Resolution', 300, 'BackgroundColor','white');
exportgraphics(fig, [base '.pdf'], 'ContentType','vector', 'BackgroundColor','white');
try, print(fig, [base '.svg'], '-dsvg'); catch ME, warning('SVG export failed: %s', ME.message); end

%% ======================= Local functions =======================
function t = coefTable_(co)
    t = table(string(co.Name), co.Estimate, co.SE, co.tStat, co.DF, co.pValue, co.Lower, co.Upper, ...
        'VariableNames', {'Name','Estimate','SE','tStat','DF','pValue','Lower','Upper'});
end

function cmap = depthPalette(base, n)
    light = 0.78*[1 1 1] + 0.22*base;
    dark  = 0.35*base;
    cmap = interp1([0 0.5 1], [light; base; dark], linspace(0, 1, n)');
    cmap = min(max(cmap, 0), 1);
end

function s = fmtP(p)
    if p < 0.0001, s = 'p<0.0001'; else, s = sprintf('p=%.4f', p); end
end
