%% Fig. 4c and 4d: R1 vs MBP (4c) and R1 vs MAP2 (4d), one panel per brain
% Each brain (1.5 mo, 5 mo, 9 y, 25 y) gets its own panel and its own colour
% palette. Dots are coloured by cortical depth (light = 0%, dark = 120%).
% Each panel has a legend (ROI dots, and the fit when drawn).
% Fig. 4b (pooled LMM) is unchanged and is NOT produced here (see Fig4b-d.m).
%
% Per brain: ordinary least squares R1 ~ x (as in the previous Fig. 4c/4d). The fitted
% line and 95% confidence band are drawn only when the slope is significant (p < 0.05). As a sensitivity check each brain is also
% fit with Region as a covariate (R1 ~ x + Region).
%
% Input : grant_correlation_for_MBP-MAP2.csv (same folder)
% Output: Fig4c_R1_vs_MBP_per_brain.(png|pdf|svg)
%         Fig4d_R1_vs_MAP2_per_brain.(png|pdf|svg)
%         Fig4cd_stats.txt, Fig4cd_stats.csv

clear; close all; clc;

%% ---------- Settings ----------
filePath = 'grant_correlation_for_MBP-MAP2.csv';
brains(1) = mkBrain(1, '1.5 months', [0.89 0.04 0.36]);  % raspberry
brains(2) = mkBrain(2, '5 months',   [0.95 0.20 0.20]);  % strawberry
brains(3) = mkBrain(3, '9 years',    [0.00 0.50 0.50]);  % teal
brains(4) = mkBrain(4, '25 years',   [0.20 0.65 0.95]);  % sky blue
DEPTH_LIM = [0 120];   % colour scale: light = 0 %, dark = 120 %
nCmap     = 256;

%% ---------- Load data ----------
T = readtable(filePath);
need = {'Region','ID','Age','R1','MBP','MAP2','depth'};
miss = setdiff(need, T.Properties.VariableNames);
if ~isempty(miss)
    error('Missing columns in CSV: %s', strjoin(miss, ', '));
end
T = T(:, need);
T.Region = categorical(string(T.Region));

stains = struct('name', {'MBP','MAP2'}, 'panel', {'4c','4d'});

%% ---------- Fit + plot ----------
rows = {};
for s = 1:numel(stains)
    xv = stains(s).name;
    fig = figure('Color','w','Units','pixels','Position',[50 50 1700 430]);
    try, theme(fig, 'light'); catch, end %#ok<NOCOM>
    tl = tiledlayout(fig, 1, 4, 'TileSpacing','compact', 'Padding','compact');

    for b = 1:numel(brains)
        B  = brains(b);
        Tb = T(T.ID == B.id, :);
        Tb = Tb(~isnan(Tb.(xv)) & ~isnan(Tb.R1), :);
        x = Tb.(xv); y = Tb.R1; d = Tb.depth;
        n = numel(x);

        % --- OLS: R1 ~ x ---
        mdl = fitlm(x, y);
        co  = mdl.Coefficients;                 % rows: (Intercept), x1
        [rP, pP] = corr(x, y);
        [rS, pS] = corr(x, y, 'Type','Spearman');

        % --- sensitivity: R1 ~ x + Region ---
        tbl = table(y, x, Tb.Region, 'VariableNames', {'R1','x','Region'});
        tbl.Region = removecats(tbl.Region);
        if numel(categories(tbl.Region)) > 1
            m2 = fitlm(tbl, 'R1 ~ x + Region');
            c2 = m2.Coefficients('x', :);
            b2 = c2.Estimate; se2 = c2.SE; p2 = c2.pValue; df2 = m2.DFE;
        else
            b2 = NaN; se2 = NaN; p2 = NaN; df2 = NaN;
        end

        rows(end+1,:) = {stains(s).panel, xv, B.label, n, ...
            co.Estimate(2), co.SE(2), co.tStat(2), mdl.DFE, co.pValue(2), ...
            co.Estimate(1), mdl.Rsquared.Ordinary, mdl.Rsquared.Adjusted, ...
            rP, pP, rS, pS, b2, se2, df2, p2}; %#ok<SAGROW>

        % --- panel ---
        ax = nexttile(tl); hold(ax, 'on');
        cmap = depthPalette(B.color, nCmap);
        colormap(ax, cmap);
        try, clim(ax, DEPTH_LIM); catch, caxis(ax, DEPTH_LIM); end %#ok<CAXIS>

        % Line of fit + 95% CI only when the slope is significant (p < 0.05)
        hFit = gobjects(0);
        if co.pValue(2) < 0.05
            xg = linspace(min(x), max(x), 100)';
            [yh, ci] = predict(mdl, xg, 'Prediction','curve', 'Alpha', 0.05);
            fill(ax, [xg; flipud(xg)], [ci(:,1); flipud(ci(:,2))], B.color, ...
                'FaceAlpha', 0.15, 'EdgeColor','none', 'HandleVisibility','off');
            hFit = plot(ax, xg, yh, '-', 'Color', B.color*0.6, 'LineWidth', 2.2);
        end
        scatter(ax, x, y, 70, d, 'filled', 'MarkerEdgeColor', B.color*0.55, ...
            'LineWidth', 0.6, 'MarkerFaceAlpha', 0.95, 'HandleVisibility','off');
        hPts = scatter(ax, nan, nan, 70, B.color, 'filled', 'MarkerEdgeColor', B.color*0.55);
        if isempty(hFit)
            legend(ax, hPts, {'ROIs (shaded by depth)'}, 'Location','best', 'Box','off', 'TextColor','k');
        else
            legend(ax, [hPts hFit], {'ROIs (shaded by depth)', 'Linear fit (95% CI)'}, ...
                'Location','best', 'Box','off', 'TextColor','k');
        end

        set(ax, 'Color','w', 'XColor','k', 'YColor','k', 'FontSize',13, ...
            'Box','off', 'TickDir','out');
        xlabel(ax, xv); ylabel(ax, 'R_1 [s^{-1}]');
        title(ax, sprintf('%s (n=%d)\n\\beta=%.3g, R^2=%.2f, %s', B.label, n, ...
            co.Estimate(2), mdl.Rsquared.Ordinary, fmtP(co.pValue(2))), ...
            'Interpreter','tex', 'FontSize',12, 'FontWeight','normal', 'Color','k');
        cb = colorbar(ax);
        cb.Ticks = [0 60 120]; cb.Label.String = 'Depth (%)';
        cb.Color = 'k';
    end

    base = sprintf('Fig%s_R1_vs_%s_per_brain', stains(s).panel, xv);
    exportgraphics(fig, [base '.png'], 'Resolution', 300, 'BackgroundColor','white');
    exportgraphics(fig, [base '.pdf'], 'ContentType','vector', 'BackgroundColor','white');
    try
        print(fig, [base '.svg'], '-dsvg');
    catch ME
        warning('SVG export failed: %s', ME.message);
    end
end

%% ---------- Stats output ----------
S = cell2table(rows, 'VariableNames', {'Panel','Predictor','Brain','n', ...
    'Slope','SE','tStat','DF','pValue','Intercept','R2','R2adj', ...
    'PearsonR','PearsonP','SpearmanRho','SpearmanP', ...
    'Slope_RegionAdj','SE_RegionAdj','DF_RegionAdj','p_RegionAdj'});
writetable(S, 'Fig4cd_stats.csv');

fid = fopen('Fig4cd_stats.txt', 'w');
fprintf(fid, 'Fig. 4c/4d per-brain regressions (written %s)\n', datestr(now)); %#ok<TNOW1,DATST>
fprintf(fid, 'Data: %s\nModel: OLS R1 ~ x within each brain; rows with missing x or R1 excluded.\n\n', filePath);
for i = 1:height(S)
    fprintf(fid, 'Fig. %s  R1 ~ %s  | %s | n=%d\n', S.Panel{i}, S.Predictor{i}, S.Brain{i}, S.n(i));
    fprintf(fid, '  slope = %.4g (SE %.4g), t(%d) = %.2f, %s\n', S.Slope(i), S.SE(i), S.DF(i), S.tStat(i), fmtP(S.pValue(i)));
    fprintf(fid, '  intercept = %.4g, R2 = %.3f (adj %.3f)\n', S.Intercept(i), S.R2(i), S.R2adj(i));
    fprintf(fid, '  Pearson r = %.3f (%s); Spearman rho = %.3f (%s)\n', S.PearsonR(i), fmtP(S.PearsonP(i)), S.SpearmanRho(i), fmtP(S.SpearmanP(i)));
    fprintf(fid, '  Region-adjusted slope = %.4g (SE %.4g), t(%g), %s\n\n', S.Slope_RegionAdj(i), S.SE_RegionAdj(i), S.DF_RegionAdj(i), fmtP(S.p_RegionAdj(i)));
end
fclose(fid);
disp(S(:, {'Panel','Brain','n','Slope','SE','tStat','DF','pValue','R2'}));
fprintf('Wrote Fig4cd_stats.txt / .csv and Fig4c/Fig4d figures to %s\n', pwd);

%% ======================= Local functions =======================
function B = mkBrain(id, label, color)
    B.id = id; B.label = label; B.color = color;
end

function cmap = depthPalette(base, n)
% Light tint (0 %) -> base colour (60 %) -> dark shade (120 %)
    light = 0.78*[1 1 1] + 0.22*base;
    dark  = 0.35*base;
    t = linspace(0, 1, n)';
    cmap = interp1([0 0.5 1], [light; base; dark], t);
    cmap = min(max(cmap, 0), 1);
end

function s = fmtP(p)
    if isnan(p),      s = 'p=NA';
    elseif p < 0.0001, s = 'p<0.0001';
    else,              s = sprintf('p=%.4f', p);
    end
end
