%% Fig. S17: LMMs of R1 on MBP and MAP2 (all samples, infant subset, child/adult subset)
% Run from this folder (needs grant_correlation_for_MBP-MAP2.csv alongside).
% All samples: Fig. S17a/b models (and R1 ~ MAP2). Subsets: infants (1.5 and 5 months) and
% child/adult (9 and 25 years). Output: FigS17_stats.txt (coefficient tables, full model display in the
% MATLAB 'Model information / fit statistics / fixed effects' format, and random-slope vs random-intercept
% likelihood-ratio tests), FigS17_coefs.csv
% Figure: FigS17_R1_vs_MBP_MAP2_by_age_group.(png|pdf|svg)
%   a) R1 vs MBP (infants | child/adult)   b) R1 vs MAP2 (infants | child/adult)
%   Model per age group: R1 ~ MBP + MAP2 + (1|ID). Lines show the fixed-effect slope of the
%   plotted predictor with the other predictor held at its group mean; line and 95% CI are
%   drawn only when the slope is significant (p < 0.05). Dots: brain palette, light (0%) to
%   dark (120%) by cortical depth.
clear; clc;
T = readtable('grant_correlation_for_MBP-MAP2.csv');
T = T(:, {'ID','Age','R1','MBP','MAP2','depth'});
sets = {'all', true(height(T),1); 'infant', T.Age < 6; 'child_adult', T.Age > 6};
specs = { ...
    'S17_MAP2', 'R1 ~ MAP2 + (1|ID)'; ...
    'S17a_ri',  'R1 ~ MBP + MAP2 + (1|ID)'; ...
    'S17a_rs',  'R1 ~ MBP + MAP2 + (MAP2|ID)'; ...
    'S17b',     'R1 ~ MBP * MAP2 + (1|ID)'};
fid = fopen('FigS17_stats.txt','w');
C = table();
lmeStore = struct();
for s = 1:size(sets,1)
    S = T(sets{s,2}, :); S.ID = categorical(S.ID);
    for m = 1:size(specs,1)
        try
            lme = fitlme(S, specs{m,2}, 'FitMethod','ML');
        catch ME
            fprintf(fid, '=== %s | %s: FAILED (%s)\n\n', sets{s,1}, specs{m,2}, ME.message); continue
        end
        co = lme.Coefficients;
        tmp = table(string(co.Name), co.Estimate, co.SE, co.tStat, co.DF, co.pValue, co.Lower, co.Upper, ...
            'VariableNames', {'Name','Estimate','SE','tStat','DF','pValue','Lower','Upper'});
        fprintf(fid, '=== %s | %s: %s | N=%d AIC=%.2f BIC=%.2f LL=%.2f ===\n', sets{s,1}, specs{m,1}, specs{m,2}, ...
            lme.NumObservations, lme.ModelCriterion.AIC, lme.ModelCriterion.BIC, lme.LogLikelihood);
        fprintf(fid, '%s\n', evalc('disp(tmp)'));
        fprintf(fid, '--- full model display ---\n%s\n', evalc('disp(lme)'));
        lmeStore.(sets{s,1}).(specs{m,1}) = lme;
        tmp.Subset = repmat(string(sets{s,1}), height(tmp), 1);
        tmp.Model = repmat(string(specs{m,1}), height(tmp), 1);
        tmp.N = repmat(lme.NumObservations, height(tmp), 1);
        tmp.AIC = repmat(lme.ModelCriterion.AIC, height(tmp), 1);
        tmp.BIC = repmat(lme.ModelCriterion.BIC, height(tmp), 1);
        tmp.LL = repmat(lme.LogLikelihood, height(tmp), 1);
        C = [C; tmp]; %#ok<AGROW>
    end
end
% Random-slope vs random-intercept likelihood-ratio tests for the Fig. S17 model
lrt = table();
for s = 1:size(sets,1)
    ri = lmeStore.(sets{s,1}).S17a_ri;  rs = lmeStore.(sets{s,1}).S17a_rs;
    cmp = compare(ri, rs, 'CheckNesting', true);
    fprintf(fid, '=== LRT %s: R1 ~ MBP + MAP2 + (1|ID) vs. R1 ~ MBP + MAP2 + (MAP2|ID): chi2(%d)=%.2f, p=%.4f ===\n', ...
        sets{s,1}, cmp.deltaDF(2), cmp.LRStat(2), cmp.pValue(2));
    lrt = [lrt; table(string(sets{s,1}), cmp.deltaDF(2), cmp.LRStat(2), cmp.pValue(2), ...
        'VariableNames', {'Subset','deltaDF','chi2','p'})]; %#ok<AGROW>
end
writetable(lrt, 'FigS17_LRT.csv');
fclose(fid);
writetable(C, 'FigS17_coefs.csv');
type FigS17_stats.txt

%% ---------- Figure S17 ----------
baseCols = [0.89 0.04 0.36; 0.95 0.20 0.20; 0.00 0.50 0.50; 0.20 0.65 0.95];
DEPTH_LIM = [0 120];
brainNames = {'1.5 months','5 months','9 years','25 years'};
groups = {'Infants (1.5 and 5 months)', T.Age < 6; 'Child/adult (9 and 25 years)', T.Age > 6};
preds  = {'MBP','a'; 'MAP2','b'};
fig = figure('Color','w','Units','pixels','Position',[100 100 1000 900]);
try, theme(fig, 'light'); catch, end %#ok<NOCOM>
tl = tiledlayout(fig, 2, 2, 'TileSpacing','compact', 'Padding','compact');
for p = 1:2
    xv = preds{p,1}; ov = preds{3-p,1};
    for g = 1:2
        S = T(groups{g,2} & ~isnan(T.MBP) & ~isnan(T.MAP2) & ~isnan(T.R1), :);
        S.ID = categorical(S.ID);
        lme = fitlme(S, 'R1 ~ MBP + MAP2 + (1|ID)', 'FitMethod','ML');
        co = lme.Coefficients; r = strcmp(co.Name, xv);
        ax = nexttile(tl); hold(ax, 'on');
        hFit = gobjects(0);
        if co.pValue(r) < 0.05
            xg = linspace(min(S.(xv)), max(S.(xv)), 100)';
            newT = table(xg, repmat(mean(S.(ov)), size(xg)), repmat(S.ID(1), size(xg)), 'VariableNames', {xv, ov, 'ID'});
            [yh, yci] = predict(lme, newT, 'Conditional', false, 'Alpha', 0.05);
            bc = mean(baseCols(2*g-1:2*g, :), 1);
            fill(ax, [xg; flipud(xg)], [yci(:,1); flipud(yci(:,2))], bc, 'FaceAlpha', 0.15, 'EdgeColor','none', 'HandleVisibility','off');
            hFit = plot(ax, xg, yh, '-', 'Color', bc*0.6, 'LineWidth', 2.2);
        end
        ids = categories(S.ID); hB = gobjects(numel(ids), 1); lab = cell(1, numel(ids));
        for b = 1:numel(ids)
            idx = S.ID == ids{b}; bcol = baseCols(str2double(ids{b}), :);
            pal = depthPalette(bcol, 256);
            k = 1 + round(255 * min(max(S.depth(idx) - DEPTH_LIM(1), 0) / diff(DEPTH_LIM), 1));
            scatter(ax, S.(xv)(idx), S.R1(idx), 60, pal(k,:), 'filled', 'MarkerEdgeColor', bcol*0.55, 'LineWidth', 0.5, 'HandleVisibility','off');
            hB(b) = scatter(ax, nan, nan, 60, bcol, 'filled', 'MarkerEdgeColor', bcol*0.55);
            lab{b} = brainNames{str2double(ids{b})};
        end
        if isempty(hFit)
            legend(ax, hB, lab, 'Location','best', 'Box','off', 'TextColor','k');
        else
            legend(ax, [hB; hFit], [lab, {'Fixed-effect slope (95% CI)'}], 'Location','best', 'Box','off', 'TextColor','k');
        end
        set(ax, 'Color','w', 'XColor','k', 'YColor','k', 'FontSize',13, 'Box','off', 'TickDir','out');
        xlabel(ax, xv); ylabel(ax, 'R_1 [s^{-1}]');
        title(ax, sprintf('%s) %s (n=%d)\n\beta=%.4f, t(%d)=%.2f, %s', preds{p,2}, groups{g,1}, lme.NumObservations, ...
            co.Estimate(r), co.DF(r), co.tStat(r), fmtP(co.pValue(r))), 'FontWeight','normal', 'FontSize',12, 'Color','k');
    end
end
base = 'FigS17_R1_vs_MBP_MAP2_by_age_group';
exportgraphics(fig, [base '.png'], 'Resolution', 300, 'BackgroundColor','white');
exportgraphics(fig, [base '.pdf'], 'ContentType','vector', 'BackgroundColor','white');
try, print(fig, [base '.svg'], '-dsvg'); catch ME, warning('SVG export failed: %s', ME.message); end

%% ======================= Local functions =======================
function cmap = depthPalette(base, n)
    light = 0.78*[1 1 1] + 0.22*base;
    dark  = 0.35*base;
    cmap = interp1([0 0.5 1], [light; base; dark], linspace(0, 1, n)');
    cmap = min(max(cmap, 0), 1);
end

function s = fmtP(p)
    if p < 0.0001, s = 'p<0.0001'; else, s = sprintf('p=%.4f', p); end
end
