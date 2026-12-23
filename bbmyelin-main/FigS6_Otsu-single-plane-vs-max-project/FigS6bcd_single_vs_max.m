%% Fig. S6b-d: single-plane vs. maximum-projection MBP coverage (Calc), age trajectory + correlation
% Data: single_vs_max.xlsx (74 ROIs/images in Calc; 13 sample labels from 9 brains).
%   Columns: Age (months), ImageID, SampleID, Otsu_Threshold, MAX-Coverage, Single_plane-Coverage
%
%   b) MBP coverage vs. age, 0-6 months      (single plane + maximum projection)
%   c) MBP coverage vs. age, 0-300 months (0-25 years)
%   d) Single-plane coverage vs. maximum-projection coverage, colored by age
%
% Trajectories (b, c): three functional forms (linear, exponential, logistic) are fit to each
% measure and age range by exact marginal maximum likelihood with a random intercept per brain
% (same model family as Fig. 1b/c, one region, so no region-specific parameters):
%     linear       y = b0 + b1*t
%     exponential  y = c + a*exp(k*t)
%     logistic     y = L / (1 + exp(-k*(t - t0)))   (10-90% transition width 4.4/k >= 1/10 of the age range,
%                                                      to avoid step-function fits between sparsely sampled ages)
% Models are compared with AIC/BIC; the lowest-AIC model is drawn. The linear mixed model
% (REML) coverage ~ Age + (1|Brain) is also reported for each range.
% Correlation (d): OLS single ~ max (slope, SE, 95% CI, R^2, p), Spearman rho, and LMM
% single ~ max + (1|Brain) because ROIs from the same brain are not independent.
%
% Brain = sample label with hemisphere/duplicate-label suffixes merged (e.g. A19-122_4mo and
% A19-122_4months are one brain; A22-97_5mo and A22-97_5mo_LH are one brain).
%
% Outputs: FigS6bcd_single_vs_max.(png|pdf|svg), FigS6_model_comparison.csv, FigS6_stats.txt/.csv
% MATLAB R2024b (Statistics Toolbox).

clear; close all; clc;
lme_dump([], '', 'FigS6');   % start a fresh <prefix>_LMM_displays.txt

%% ---------- Settings ----------
INFANT_MAX_AGE = 6;                        % months, panel b range
CALC_COLOR     = [0.60 0.20 0.80];         % Calc / V1 purple (single plane)
MAX_COLOR      = [0.45 0.45 0.45];         % maximum projection (grey)
MODEL_NAMES    = {'linear', 'exponential', 'logistic'};
TICKS_B        = 0:1:6;
TICKS_C        = [0 24 108 300];
% age colors for panel d (months): 0 blue, 1 red, 1.5 green, 4 purple, 5 orange, 6 aqua,
% 24 magenta, 108 yellow, 300 teal
AGE_VALS   = [0 1 1.5 4 5 6 24 108 300];
AGE_COLORS = [0.00 0.45 0.95; 0.90 0.15 0.15; 0.20 0.70 0.30; 0.55 0.15 0.75; 1.00 0.55 0.00; ...
              0.00 0.85 0.85; 0.85 0.00 0.85; 0.95 0.85 0.10; 0.00 0.50 0.50];
AGE_LABELS = {'0 mo', '1 mo', '1.5 mo', '4 mo', '5 mo', '6 mo', '24 mo (2 y)', '108 mo (9 y)', '300 mo (25 y)'};

%% ---------- Load ----------
opts = detectImportOptions('single_vs_max.xlsx');
opts.VariableNamingRule = 'preserve';
T0 = readtable('single_vs_max.xlsx', opts);
T = table(T0{:,2}, string(T0{:,3}), string(T0{:,4}), T0{:,5}, T0{:,6}, T0{:,7}, ...
    'VariableNames', {'Age', 'ImageID', 'SampleID', 'Otsu', 'Max', 'Single'});
T = T(~isnan(T.Age) & ~isnan(T.Max) & ~isnan(T.Single), :);
% The spreadsheet codes the 9-year-old brain (A22-49) as 180 months; 9 y = 108 months (as in Fig. 1).
T.Age(T.Age == 180) = 108;
tok = regexp(T.SampleID, '^(A\d+-\d+|\d+)', 'match', 'once');
T.Brain = categorical(tok);
fprintf('ROIs: %d | brains: %d | ages (months): %s\n', height(T), numel(categories(T.Brain)), mat2str(unique(T.Age)'));
disp(groupsummary(T, {'Brain', 'Age'}));

ranges(1).name = 'Fig. S6b: 0-6 months';   ranges(1).T = T(T.Age <= INFANT_MAX_AGE, :);
ranges(1).xlim = [-0.3 INFANT_MAX_AGE + 0.3]; ranges(1).ticks = TICKS_B;
ranges(2).name = 'Fig. S6c: 0-300 months'; ranges(2).T = T;
ranges(2).xlim = [-5 max(T.Age) + 10];        ranges(2).ticks = TICKS_C;
measures = {'Single', 'Max'}; mLabel = {'Single plane', 'Maximum projection'};

%% ---------- Model comparison + LMM per range and measure ----------
comp = table(); best = cell(numel(ranges), 2); lmmTxt = '';
for ri = 1:numel(ranges)
    R = ranges(ri).T;
    for mi = 1:2
        y = R.(measures{mi}); t = R.Age; g = double(R.Brain);
        fits = cell(1, 3);
        for fi = 1:3
            fits{fi} = fitCurve(t, y, g, MODEL_NAMES{fi});   % logistic transition width >= 1/10 of the age range
        end
        AIC = cellfun(@(f) f.AIC, fits); BIC = cellfun(@(f) f.BIC, fits);
        [~, ib] = min(AIC); best{ri, mi} = fits{ib};
        for fi = 1:3
            tag = '';
            if AIC(fi) == min(AIC) && BIC(fi) == min(BIC), tag = 'Lowest AIC/BIC';
            elseif AIC(fi) == min(AIC), tag = 'Lowest AIC';
            elseif BIC(fi) == min(BIC), tag = 'Lowest BIC'; end
            comp = [comp; table(string(ranges(ri).name), string(mLabel{mi}), string(MODEL_NAMES{fi}), numel(y), fits{fi}.k, ...
                fits{fi}.AIC, fits{fi}.BIC, fits{fi}.LL, AIC(fi) - min(AIC), string(tag), ...
                'VariableNames', {'Range','Measure','Model','N','nParameters','AIC','BIC','LogLik','dAIC','BestFit'})]; %#ok<AGROW>
        end
        Rl = R; Rl.y = y; Rl.Age_cont = t;
        lme = fitlme(Rl, 'y ~ Age_cont + (1|Brain)', 'FitMethod', 'REML');
        lme_dump(lme, [char(string(ranges(ri).name)) ' | ' char(string(mLabel{mi}))], 'FigS6');
        co = lme.Coefficients; r = strcmp(co.Name, 'Age_cont');
        lmmTxt = [lmmTxt, sprintf('%s | %s | LMM (REML) coverage ~ Age + (1|Brain), N=%d: slope = %.5f (SE %.5f), 95%% CI [%.5f, %.5f], t(%d) = %.2f, p = %.3g\n', ...
            ranges(ri).name, mLabel{mi}, lme.NumObservations, co.Estimate(r), co.SE(r), co.Lower(r), co.Upper(r), co.DF(r), co.tStat(r), co.pValue(r))]; %#ok<AGROW>
    end
end
writetable(comp, 'FigS6_model_comparison.csv');
disp(comp);
fprintf('%s', lmmTxt);

%% ---------- Panel d statistics ----------
lm = fitlm(T.Max, T.Single);
b = lm.Coefficients; ci = coefCI(lm);
rho = corr(T.Max, T.Single, 'Type', 'Spearman');
Td = T; Td.x = T.Max; Td.y = T.Single;
lmeD = fitlme(Td, 'y ~ x + (1|Brain)', 'FitMethod', 'REML');
lme_dump(lmeD, 'Single vs. max agreement', 'FigS6');
cD = lmeD.Coefficients; rD = strcmp(cD.Name, 'x');
dTxt = sprintf(['Fig. S6d: single plane ~ maximum projection (N=%d ROIs)\n' ...
    '  OLS slope = %.4f (SE %.4f), 95%% CI [%.4f, %.4f], t(%d) = %.2f, p = %.3g; intercept = %.4f (SE %.4f); R^2 = %.4f\n' ...
    '  Spearman rho = %.4f\n' ...
    '  LMM (REML) single ~ max + (1|Brain): slope = %.4f (SE %.4f), 95%% CI [%.4f, %.4f], t(%d) = %.2f, p = %.3g\n'], ...
    height(T), b.Estimate(2), b.SE(2), ci(2,1), ci(2,2), lm.DFE, b.tStat(2), b.pValue(2), b.Estimate(1), b.SE(1), lm.Rsquared.Ordinary, rho, ...
    cD.Estimate(rD), cD.SE(rD), cD.Lower(rD), cD.Upper(rD), cD.DF(rD), cD.tStat(rD), cD.pValue(rD));
fprintf('\n%s', dTxt);
fid = fopen('FigS6_stats.txt', 'w');
fprintf(fid, 'Fig. S6 statistics\n\nMODEL COMPARISON (ML, random intercept per brain)\n%s\nLINEAR MIXED MODELS\n%s\n%s', ...
    regexprep(evalc('disp(comp)'), '</?strong>', ''), lmmTxt, dTxt);
fclose(fid);
statsTbl = table(lm.Coefficients.Estimate(2), lm.Coefficients.SE(2), ci(2,1), ci(2,2), lm.Rsquared.Ordinary, lm.Coefficients.pValue(2), rho, cD.Estimate(rD), cD.SE(rD), cD.pValue(rD), ...
    'VariableNames', {'OLS_slope', 'OLS_SE', 'CI_low', 'CI_high', 'R2', 'OLS_p', 'Spearman_rho', 'LMM_slope', 'LMM_SE', 'LMM_p'});
writetable(statsTbl, 'FigS6_stats.csv');

%% ---------- Figure ----------
fig = figure('Color', 'w', 'Position', [50 50 1500 470], 'InvertHardcopy', 'off');
try theme(fig, 'light'); catch, end %#ok<NOCOM>
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for ri = 1:2
    ax = nexttile(tl); hold(ax, 'on'); styleAx(ax);
    R = ranges(ri).T; h = gobjects(1, 3);
    h(1) = scatter(ax, R.Age, R.Max, 28, MAX_COLOR, 'o', 'LineWidth', 1);
    h(2) = scatter(ax, R.Age, R.Single, 30, CALC_COLOR, 'filled', 'MarkerFaceAlpha', 0.75, 'MarkerEdgeColor', 'w');
    tg = linspace(ranges(ri).xlim(1), ranges(ri).xlim(2), 300)';
    tg = tg(tg >= 0);
    h(3) = plot(ax, tg, predictCurve(best{ri, 1}, tg), '-', 'Color', CALC_COLOR, 'LineWidth', 2.5);   % single-plane fit only
    xlim(ax, ranges(ri).xlim); set(ax, 'XTick', ranges(ri).ticks);
    xlabel(ax, 'Age (months)'); ylabel(ax, 'MBP coverage (%)');
    title(ax, sprintf('%s: best fit = %s', ranges(ri).name, best{ri, 1}.name), 'FontWeight', 'normal');
    legend(ax, h, {'Max projection (ROI)', 'Single plane (ROI)', sprintf('Single plane: %s fit', best{ri, 1}.name)}, ...
        'Location', 'northwest', 'Box', 'off', 'TextColor', 'k');
end
axd = nexttile(tl); hold(axd, 'on'); styleAx(axd);
hd = gobjects(1, numel(AGE_VALS));
for ai = 1:numel(AGE_VALS)
    m = T.Age == AGE_VALS(ai);
    hd(ai) = scatter(axd, T.Max(m), T.Single(m), 36, AGE_COLORS(ai, :), 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.4);
end
xm = [0 max(T.Max) * 1.05]; hf = plot(axd, xm, b.Estimate(1) + b.Estimate(2) * xm, 'k-', 'LineWidth', 2);
xlim(axd, xm); ylim(axd, [0 max(T.Single) * 1.1]);
xlabel(axd, 'Maximum-projection MBP coverage (%)'); ylabel(axd, 'Single-plane MBP coverage (%)');
title(axd, sprintf('Fig. S6d: slope = %.2f \\pm %.3f, R^2 = %.2f', b.Estimate(2), b.SE(2), lm.Rsquared.Ordinary), 'FontWeight', 'normal');
legend(axd, [hd, hf], [AGE_LABELS, {'OLS fit'}], 'Location', 'northwest', 'Box', 'off', 'TextColor', 'k', 'NumColumns', 1);
exportgraphics(fig, 'FigS6bcd_single_vs_max.png', 'Resolution', 300);
exportgraphics(fig, 'FigS6bcd_single_vs_max.pdf', 'ContentType', 'vector');
try saveas(fig, 'FigS6bcd_single_vs_max.svg'); catch ME, warning('SVG export failed: %s', ME.message); end
fprintf('\n=== Outputs written to %s ===\n', pwd);

%% ====================== Local functions ======================
function styleAx(ax)
    set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'Box', 'off', 'TickDir', 'out', 'FontSize', 11);
    ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k'; ax.Title.Color = 'k';
end

function F = fitCurve(t, y, g, name)
    % exact marginal ML of y = f(t; theta) + u_brain + e, u ~ N(0,su^2), e ~ N(0,se^2)
    [~, ~, gi] = unique(g); nB = max(gi); rng_t = max(max(t) - min(t), 1); ymax = max(y); ymin = min(y); yr = max(ymax - ymin, 1e-6);
    switch name
        case 'linear'
            th0 = {[ymin, yr / rng_t]}; np = 2;
        case 'exponential'
            th0 = {};
            for k = [-6 -2 -0.7 0.7 2 6] / rng_t
                th0{end+1} = [0, max(y) / max(exp(k * max(t)), 1e-3), k]; %#ok<AGROW>
                th0{end+1} = [ymax, -yr, k]; %#ok<AGROW>
            end
            np = 3;
        case 'logistic'
            th0 = {};
            for t0 = rng_t * [0.1 0.3 0.6]
                for k = [2 6 20] / rng_t
                    th0{end+1} = [1.2 * ymax, k, t0]; %#ok<AGROW>
                end
            end
            np = 3;
    end
    ops = optimset('MaxFunEvals', 2e4, 'MaxIter', 2e4, 'TolX', 1e-9, 'TolFun', 1e-12, 'Display', 'off');
    bestF = inf; bestTh = [];
    for i = 1:numel(th0)
        x0 = [th0{i}, log(0.5 * std(y) + 1e-3), log(0.5 * std(y) + 1e-3)];
        [x, f] = fminsearch(@(x) nll(x, t, y, gi, nB, name, np), x0, ops);
        [x, f] = fminsearch(@(x) nll(x, t, y, gi, nB, name, np), x, ops);
        if f < bestF, bestF = f; bestTh = x; end
    end
    F.name = name; F.theta = bestTh(1:np); F.LL = -bestF; F.k = np + 2; n = numel(y);
    F.AIC = 2 * F.k - 2 * F.LL; F.BIC = F.k * log(n) - 2 * F.LL;
end

function v = nll(x, t, y, gi, nB, name, np)
    mu = curveFun(x(1:np), t, name);
    if any(~isfinite(mu)), v = inf; return; end
    if strcmp(name, 'logistic') && x(2) > 44 / max(range(t), 1), v = inf; return; end   % 10-90% width >= range/10
    se2 = exp(2 * x(np + 1)); su2 = exp(2 * x(np + 2)); r = y - mu; v = 0;
    for b = 1:nB
        m = gi == b; nb = sum(m); rb = r(m); den = se2 + nb * su2;
        ld = (nb - 1) * log(se2) + log(den);
        q = (sum(rb.^2) - su2 / den * sum(rb)^2) / se2;
        v = v + 0.5 * (ld + q + nb * log(2 * pi));
    end
end

function mu = curveFun(th, t, name)
    switch name
        case 'linear',      mu = th(1) + th(2) * t;
        case 'exponential', mu = th(1) + th(2) * exp(th(3) * t);
        case 'logistic',    mu = th(1) ./ (1 + exp(-th(2) * (t - th(3))));
    end
end

function mu = predictCurve(F, t)
    mu = curveFun(F.theta, t, F.name);
end
