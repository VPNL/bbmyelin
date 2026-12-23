%% Fig. 1b,c  --  MBP coverage vs. age (continuous), model comparison, best-fit plot
%
% Replaces the categorical Age_group analysis in Fig1bc.m (left untouched).
%
%   * Age (months) is a CONTINUOUS predictor.
%   * Fig. 1b = 0-6 months only; Fig. 1c = whole age range (0-300 months).
%   * Three functional forms are fit to each range, with a separate set of
%     parameters for each region (Calc, CoS, FG) and a random intercept for
%     each slide (same random-effects structure for all three, ML estimation):
%         linear       y = b0 + b1*t
%         exponential  y = c + a*exp(k*t)        (growth if k>0, saturating if k<0)
%         logistic     y = L / (1 + exp(-k*(t - t0)))      (sigmoid)
%   * Models are compared with AIC, BIC and log-likelihood (-> Supplemental
%     Table S5A); ONLY the best model (lowest AIC, see MODEL_CRITERION) is plotted.
%   * The linear mixed model (fitlme, REML) with Region x Age is still reported
%     (ANOVA + region-specific slopes) for the manuscript's linear statistics.
%   * Random intercept is per slide AND age (Slide_ID = Age_Slide_number):
%     slide number 151 occurs at both 6 and 24 months in Fig1_bc.csv.
%
% Mixed-model likelihood for the nonlinear forms:
%     y_ij = f_region(t_ij; theta) + u_i + e_ij,  u_i ~ N(0,su^2),  e_ij ~ N(0,se^2)
% The marginal likelihood is Gaussian and exact (random intercept is additive),
% so it is maximised directly with fminsearch (no Optimization Toolbox needed).
% For the linear form this reproduces the ML log-likelihood of fitlme.
%
% Data: Fig1_bc.csv (same folder).   MATLAB R2024b (Statistics Toolbox).

clear; clc; close all;
lme_dump([], '', 'Fig1bc');   % start a fresh <prefix>_LMM_displays.txt

%% ------------------------- Settings ------------------------------------
INFANT_MAX_AGE  = 6;                    % months; Fig. 1b range (0-6 months)
MODEL_CRITERION = 'AIC';                % 'AIC' or 'BIC': picks the model to plot
MODEL_NAMES     = {'linear','exponential','logistic'};
N_STARTS        = 3;                    % optimizer start points per nonlinear fit
REGIONS         = {'Calc','CoS','FG'};  % first = reference level of linear LMM
COLORS          = [0.6 0.2 0.8;  ...    % Calc  purple
                   0.2 0.8 0.4;  ...    % CoS   green
                   1.0 0.4 0.7];        % FG    pink
ALPHA           = 0.05;
TICKS_1B        = 0:1:6;                % months
TICKS_1C        = [0 6 24 108 300];     % months

%% ------------------------- Load and prepare ----------------------------
% Slide_number MUST be read as text: ten sections have labels such as '5mo_101',
% '9yr_75', '25yr_122'. With the default import, MATLAB reads the column as
% numeric and turns those labels into NaN, so fitlme silently drops the rows.
opts = detectImportOptions('Fig1_bc.csv');
opts = setvartype(opts, 'Slide_number', 'string');
data = readtable('Fig1_bc.csv', opts);
data = data(:, {'MBP_coverage','Slide_number','Region','Age','Age_group'});
data = data(~isnan(data.MBP_coverage) & ~isnan(data.Age), :);
assert(~any(ismissing(data.Slide_number)), 'Missing Slide_number values after import.');

data.Slide_number = string(data.Slide_number);
data.Region       = categorical(string(data.Region), REGIONS);
data.Age_group    = categorical(string(data.Age_group));
data.Slide_ID     = categorical(string(data.Age) + "_" + data.Slide_number);
assert(~any(isundefined(data.Slide_ID)), 'Undefined Slide_ID values.');
data.Age_cont     = data.Age;                       % months

infant = data(data.Age <= INFANT_MAX_AGE, :);
infant.Slide_ID = removecats(infant.Slide_ID);

fprintf('Full range : %d sections, %d slides, ages %g-%g months\n', ...
    height(data), numel(categories(data.Slide_ID)), min(data.Age), max(data.Age));
fprintf('0-%g months: %d sections, %d slides\n\n', INFANT_MAX_AGE, ...
    height(infant), numel(categories(infant.Slide_ID)));
disp(groupsummary(data, {'Age','Region'}));

ranges(1).label = 'Fig. 1c: whole age range (0-300 months)';
ranges(1).short = 'Myelin coverage, 0-300 months';
ranges(1).T     = data;
ranges(1).file  = 'Fig1c_MBP_allAges_bestFit';
ranges(1).xlim  = [-5 max(data.Age)+10];
ranges(1).ticks = TICKS_1C;
ranges(1).showCI = true;    % 95% CI band around the best-fit curves
ranges(2).label = sprintf('Fig. 1b: 0-%g months', INFANT_MAX_AGE);
ranges(2).short = sprintf('Myelin coverage, 0-%g months', INFANT_MAX_AGE);
ranges(2).T     = infant;
ranges(2).file  = 'Fig1b_MBP_0-6mo_bestFit';
ranges(2).xlim  = [-0.3 INFANT_MAX_AGE+0.3];
ranges(2).ticks = TICKS_1B;
ranges(2).showCI = false;   % Fig. 1b: no confidence intervals

%% -------------- Linear mixed model (fitlme, REML): manuscript stats ----
formula = 'MBP_coverage ~ Region * Age_cont + (1|Slide_ID)';
lmeFull   = fitlme(data,   formula, 'FitMethod', 'REML');
lmeInfant = fitlme(infant, formula, 'FitMethod', 'REML');
lme_dump(lmeFull, 'Fig 1c: whole age range', 'Fig1bc'); lme_dump(lmeInfant, 'Fig 1b: infant range', 'Fig1bc');
repFull   = reportModel(lmeFull,   'LINEAR LMM (REML), FIG. 1c: WHOLE AGE RANGE', REGIONS, ALPHA);
repInfant = reportModel(lmeInfant, sprintf('LINEAR LMM (REML), FIG. 1b: 0-%g MONTHS', INFANT_MAX_AGE), REGIONS, ALPHA);
linRep = {repFull, repInfant};

%% -------------------- Compare functional forms -------------------------
% Same data, same random-effects structure, ML estimation -> AIC/BIC comparable.
compTbl = table();
best    = cell(1, numel(ranges));
bestLRT = cell(1, numel(ranges));
compStr = cell(1, numel(ranges));

for ri = 1:numel(ranges)
    T = ranges(ri).T;
    fprintf('\n========================================================\n');
    fprintf('MODEL COMPARISON - %s  (n=%d sections)\n', ranges(ri).label, height(T));
    fprintf('========================================================\n');

    fits = cell(1, numel(MODEL_NAMES));
    for mi = 1:numel(MODEL_NAMES)
        fprintf('Fitting %-12s ... ', MODEL_NAMES{mi});
        fits{mi} = fitMixedCurve(T, MODEL_NAMES{mi}, numel(REGIONS), false, N_STARTS);
        fprintf('logLik=%8.2f  AIC=%8.2f  BIC=%8.2f  (%d parameters)\n', ...
            fits{mi}.LL, fits{mi}.AIC, fits{mi}.BIC, fits{mi}.k);
    end

    LL  = cellfun(@(f) f.LL,  fits);  AIC = cellfun(@(f) f.AIC, fits);
    BIC = cellfun(@(f) f.BIC, fits);  K   = cellfun(@(f) f.k,   fits);
    if strcmp(MODEL_CRITERION, 'BIC'), crit = BIC; else, crit = AIC; end
    [~, ib] = min(crit);
    dAIC = AIC - min(AIC);  w = exp(-dAIC/2); w = w/sum(w);
    isBestAIC = AIC == min(AIC);  isBestBIC = BIC == min(BIC);

    fprintf('\n%-12s %4s %10s %10s %10s %8s %8s\n', 'Model', 'k', 'logLik', 'AIC', 'BIC', 'dAIC', 'weight');
    bestTxt = cell(numel(MODEL_NAMES), 1);
    for mi = 1:numel(MODEL_NAMES)
        bestTxt{mi} = '';
        if isBestAIC(mi) && isBestBIC(mi), bestTxt{mi} = 'Lowest AIC/BIC';
        elseif isBestAIC(mi),              bestTxt{mi} = 'Lowest AIC';
        elseif isBestBIC(mi),              bestTxt{mi} = 'Lowest BIC';
        end
        fprintf('%-12s %4d %10.2f %10.2f %10.2f %8.2f %8.3f  %s\n', MODEL_NAMES{mi}, K(mi), ...
            LL(mi), AIC(mi), BIC(mi), dAIC(mi), w(mi), bestTxt{mi});
    end
    close_models = MODEL_NAMES(dAIC < 2);
    if numel(close_models) > 1
        fprintf('NOTE: models within 2 AIC units of the best: %s (not clearly distinguishable).\n', ...
            strjoin(close_models, ', '));
    end

    compTbl = [compTbl; table(repmat({ranges(ri).short}, numel(MODEL_NAMES), 1), MODEL_NAMES(:), ...
        K(:), AIC(:), BIC(:), LL(:), dAIC(:), w(:), bestTxt, ...
        'VariableNames', {'Measure','Model','nParameters','AIC','BIC','LogLikelihood','dAIC','AkaikeWeight','BestFit'})]; %#ok<AGROW>

    best{ri} = fits{ib};
    fprintf('\nBest model by %s: %s\n', MODEL_CRITERION, MODEL_NAMES{ib});

    % Do the regions differ?  region-specific vs. one shared curve (LRT, nested)
    shared = fitMixedCurve(T, MODEL_NAMES{ib}, numel(REGIONS), true, N_STARTS);
    chi2 = 2*(best{ri}.LL - shared.LL); dfL = best{ri}.k - shared.k;
    pL = 1 - chi2cdf(max(chi2, 0), dfL);
    bestLRT{ri} = sprintf('Region-specific vs. shared %s curve: LRT chi2(%d)=%.2f, p=%s', ...
        MODEL_NAMES{ib}, dfL, chi2, fmtP(pL));
    fprintf('%s\n', bestLRT{ri});

    fprintf('\nBest-model parameters (original units; SE from numerical Hessian):\n%s', paramText(best{ri}, REGIONS));

    cs = sprintf('%s%s', ranges(ri).label, newline);
    for mi = 1:numel(MODEL_NAMES)
        cs = [cs, sprintf('  %-12s k=%d, logLik=%.2f, AIC=%.2f, BIC=%.2f, dAIC=%.2f  %s', MODEL_NAMES{mi}, ...
            K(mi), LL(mi), AIC(mi), BIC(mi), dAIC(mi), bestTxt{mi}), newline]; %#ok<AGROW>
    end
    compStr{ri} = [cs, 'Best model (', MODEL_CRITERION, '): ', MODEL_NAMES{ib}, newline, bestLRT{ri}, newline, ...
        paramText(best{ri}, REGIONS)];
end

writetable(compTbl, 'MBP_model_comparison_Fig1bc.csv');
fprintf('\nModel comparison saved to MBP_model_comparison_Fig1bc.csv\n');

%% ------------------------- Plot ONLY the best model --------------------
for ri = 1:numel(ranges)
    nm = best{ri}.M.name;
    ttl = sprintf('%s: best fit = %s', ranges(ri).short, nm);
    sub = sprintf('%s = %.1f; %s', MODEL_CRITERION, best{ri}.(MODEL_CRITERION), bestLRT{ri});
    fig = plotBest(ranges(ri).T, best{ri}, REGIONS, COLORS, ranges(ri).xlim, ranges(ri).ticks, ttl, sub, ranges(ri).showCI);
    exportgraphics(fig, [ranges(ri).file '.png'], 'Resolution', 300);
    exportgraphics(fig, [ranges(ri).file '.pdf'], 'ContentType', 'vector');
end

%% ------------------------- Supplemental table text ---------------------
grpNames = categories(data.Age_group);
valuesStr = ''; nStr = '';
for i = 1:numel(grpNames)
    lab = char(grpNames{i});  lab = lab(3:end);          % drop 'a_' prefix
    sel = data.Age_group == grpNames{i};
    valuesStr = [valuesStr, lab, ':', newline];
    nStr      = [nStr, sprintf('%s: %d sections', lab, nnz(sel)), newline];
    for r = 1:numel(REGIONS)
        v = data.MBP_coverage(sel & data.Region == REGIONS{r});
        if ~isempty(v)
            valuesStr = [valuesStr, sprintf('%s: %.2f+/-%.2f', REGIONS{r}, ...
                mean(v), std(v)/sqrt(numel(v))), newline]; %#ok<AGROW>
        end
    end
end

statStr = ['MODEL COMPARISON (ML; region-specific parameters; random intercept per slide):', newline, ...
    compStr{1}, newline, compStr{2}, newline, ...
    'LINEAR MIXED MODEL (REML): MBP coverage ~ Region * Age (continuous, months) + (1|slide)', newline, ...
    sprintf('Whole age range (n=%d sections, %d slides):', height(data), numel(categories(data.Slide_ID))), newline, ...
    linRep{1}.anovaStr, linRep{1}.slopeStr, newline, ...
    sprintf('0-%g months (n=%d sections, %d slides):', INFANT_MAX_AGE, height(infant), numel(categories(infant.Slide_ID))), newline, ...
    linRep{2}.anovaStr, linRep{2}.slopeStr];

supp = table({'Fig. 1bc'}, ...
    {'MBP coverage (%) of individual sections in Calc, CoS, and FG across age'}, ...
    {valuesStr}, {nStr}, {statStr}, ...
    'VariableNames', {'Supplemental_Fig','Measure','Values','N','Statistical_test'});
writetable(supp, 'MBP_Supplemental_Table_continuousAge.csv');

fid = fopen('MBP_Supplemental_Table_continuousAge.txt', 'w');
fprintf(fid, '%s', ['SUPPLEMENTAL TABLE - MBP coverage (Fig. 1bc), continuous age', newline, newline, ...
    'Descriptive values (mean+/-SEM of sections) by age group:', newline, valuesStr, newline, ...
    'Sample sizes:', newline, nStr, newline, 'Statistical tests:', newline, statStr, newline]);
fclose(fid);

fprintf('\n%s\n', statStr);
fprintf('\n=== Outputs written to %s ===\n', pwd);
fprintf('  Fig1b_MBP_0-6mo_bestFit.(png|pdf), Fig1c_MBP_allAges_bestFit.(png|pdf)\n');
fprintf('  MBP_model_comparison_Fig1bc.csv   (-> Supplemental Table S5A)\n');
fprintf('  MBP_Supplemental_Table_continuousAge.(csv|txt)\n');

%% ========================= Local functions ==============================

% ---------- model library ----------
% Time is rescaled to ts = Age/scale (scale = oldest age in the fit) for
% numerical stability; mult(scale) converts parameters back to months.
function M = getModel(name)
    M.name = name;
    switch name
        case 'linear'
            M.n     = 2;
            M.f     = @(p, ts) p(1) + p(2).*ts;
            M.names = {'intercept (%)', 'slope (% per month)'};
            M.mult  = @(scale) [1, 1/scale];
            M.start = @(ts, y) startLinear(ts, y);
        case 'exponential'
            M.n     = 3;
            M.f     = @(p, ts) p(1) + p(2).*exp(min(max(p(3).*ts, -50), 50));
            M.names = {'c, offset (%)', 'a, amplitude (%)', 'k, rate (per month)'};
            M.mult  = @(scale) [1, 1, 1/scale];
            M.start = @(ts, y) startExponential(ts, y);
        case 'logistic'
            M.n     = 3;
            M.f     = @(p, ts) p(1) ./ (1 + exp(min(max(-p(2).*(ts - p(3)), -50), 50)));
            M.names = {'L, asymptote (%)', 'k, steepness (per month)', 't0, midpoint (months)'};
            M.mult  = @(scale) [1, 1/scale, scale];
            M.start = @(ts, y) startLogistic(ts, y);
        otherwise
            error('Unknown model "%s".', name);
    end
end

function S = startLinear(ts, y)
    b = polyfit(ts, y, 1);  S = [b(2), b(1)];
end

function S = startExponential(ts, y)
    ks = [-8 -4 -2 2 4 6 8 12];  cand = zeros(numel(ks), 4);
    for i = 1:numel(ks)
        X = [ones(size(ts)), exp(ks(i)*ts)];
        c = X \ y;  cand(i,:) = [sum((y - X*c).^2), c(1), c(2), ks(i)];
    end
    cand = sortrows(cand, 1);  S = cand(1:3, 2:4);
end

function S = startLogistic(ts, y)
    ks = [5 10 20 40 80];  t0s = quantile(ts, [0.2 0.35 0.5 0.65 0.8]);
    cand = zeros(numel(ks)*numel(t0s), 4);  q = 0;
    for i = 1:numel(ks)
        for j = 1:numel(t0s)
            g = 1 ./ (1 + exp(-ks(i)*(ts - t0s(j))));
            L = max((g'*y) / (g'*g), 1e-3);
            q = q + 1;  cand(q,:) = [sum((y - L*g).^2), L, ks(i), t0s(j)];
        end
    end
    cand = sortrows(cand, 1);  S = cand(1:3, 2:4);
end

% ---------- mixed-effects fit by exact marginal ML ----------
function R = fitMixedCurve(T, modelName, nRegions, pooled, nStarts)
    M      = getModel(modelName);
    scale  = max(T.Age);
    ts     = T.Age / scale;
    y      = T.MBP_coverage;
    slideIdx = grp2idx(T.Slide_ID);
    if pooled, regIdx = ones(height(T), 1); nR = 1;
    else,      regIdx = double(T.Region);    nR = nRegions; end

    obj  = @(th) negLL(th, M, regIdx, ts, y, slideIdx, nR);
    opts = optimset('MaxFunEvals', 4e4, 'MaxIter', 4e4, 'TolX', 1e-9, 'TolFun', 1e-11, 'Display', 'off');
    if strcmp(modelName, 'linear'), nS = 1; else, nS = nStarts; end

    bestF = Inf;  bestTh = [];
    for s = 1:nS
        th = [];
        for r = 1:nR
            idx = regIdx == r;
            S = M.start(ts(idx), y(idx));
            th = [th, S(min(s, size(S,1)), :)]; %#ok<AGROW>
        end
        th = [th, log(2), log(2)];                       % log SD(slide), log SD(residual)
        f = Inf;
        for rep = 1:6                                    % restart fminsearch until settled
            [th, f] = fminsearch(obj, th, opts);
        end
        if f < bestF, bestF = f; bestTh = th; end
    end

    R.M = M;  R.scale = scale;  R.nR = nR;
    R.theta = bestTh;  R.nll = bestF;  R.LL = -bestF;
    R.k = numel(bestTh);  nObs = height(T);
    R.AIC = 2*R.k + 2*bestF;  R.BIC = R.k*log(nObs) + 2*bestF;

    % Wald covariance from the numerical Hessian (NaN if not positive definite)
    H = numHessian(obj, bestTh);
    [~, flag] = chol((H + H')/2);
    if flag == 0
        R.cov = inv((H + H')/2);  R.se = sqrt(diag(R.cov))';
    else
        R.cov = [];  R.se = NaN(size(bestTh));
        warning('Hessian not positive definite for %s; no SE/CI for this fit.', modelName);
    end
end

function v = negLL(th, M, regIdx, ts, y, slideIdx, nR)
    n   = M.n;
    su2 = exp(2*th(end-1));  se2 = exp(2*th(end));
    mu  = zeros(size(y));
    for r = 1:nR
        idx = regIdx == r;
        mu(idx) = M.f(th((r-1)*n + (1:n)), ts(idx));
    end
    res = y - mu;
    N  = accumarray(slideIdx, 1);
    S1 = accumarray(slideIdx, res);
    S2 = accumarray(slideIdx, res.^2);
    V  = se2 + N*su2;
    v  = 0.5*sum((N-1)*log(se2) + log(V) + N*log(2*pi) + (S2 - (su2./V).*S1.^2)/se2);
    if ~isfinite(v), v = 1e12; end
end

function Hs = numHessian(fun, x)
    n = numel(x);  Hs = zeros(n);
    h = 1e-4 * max(abs(x), 1);
    for i = 1:n
        for j = i:n
            ei = zeros(size(x)); ei(i) = h(i);
            ej = zeros(size(x)); ej(j) = h(j);
            Hs(i,j) = (fun(x+ei+ej) - fun(x+ei-ej) - fun(x-ei+ej) + fun(x-ei-ej)) / (4*h(i)*h(j));
            Hs(j,i) = Hs(i,j);
        end
    end
end

function [yhat, lo, hi] = predictCurve(R, r, ages)
    % Fixed-effects (population) curve for region r with 95% Wald CI (delta method)
    if R.nR == 1, r = 1; end
    n = R.M.n;  ii = (r-1)*n + (1:n);
    p = R.theta(ii);  ts = ages(:)/R.scale;
    yhat = R.M.f(p, ts);
    lo = NaN(size(yhat)); hi = NaN(size(yhat));
    if isempty(R.cov), return; end
    G = zeros(numel(ts), n);
    for j = 1:n
        h = 1e-6*max(abs(p(j)), 1);
        p1 = p; p1(j) = p1(j) + h;  p2 = p; p2(j) = p2(j) - h;
        G(:,j) = (R.M.f(p1, ts) - R.M.f(p2, ts)) / (2*h);
    end
    se = sqrt(max(sum((G*R.cov(ii,ii)).*G, 2), 0));
    lo = yhat - 1.96*se;  hi = yhat + 1.96*se;
end

function s = paramText(R, regions)
    n = R.M.n;  mult = R.M.mult(R.scale);  s = '';
    nR = R.nR;
    for r = 1:nR
        ii = (r-1)*n + (1:n);
        ps = R.theta(ii).*mult;  se = R.se(ii).*mult;
        parts = cell(1, n);
        for j = 1:n
            parts{j} = sprintf('%s = %.4g (SE %.3g)', R.M.names{j}, ps(j), se(j));
        end
        if nR == 1, lab = 'All regions'; else, lab = regions{r}; end
        s = [s, '  ', lab, ': ', strjoin(parts, '; '), newline]; %#ok<AGROW>
    end
    s = [s, sprintf('  Slide random-intercept SD = %.3f; residual SD = %.3f', ...
        exp(R.theta(end-1)), exp(R.theta(end))), newline];
end

% ---------- plotting ----------
function fig = plotBest(T, R, regions, colors, xl, tickMonths, ttl, subtitleTxt, showCI)
    % Individual sections (points) + best-model curve per region (95% CI band if showCI).
    % Points are nudged slightly along x by region (display only) so regions at
    % the same age do not overlap; the curves are not nudged.
    fig = figure('Position', [100 100 900 620], 'Color', 'w'); hold on;
    dx  = 0.012 * diff(xl);
    hLine = gobjects(numel(regions), 1);
    ages = linspace(min(T.Age), max(T.Age), 300)';
    for k = 1:numel(regions)
        Tk = T(T.Region == regions{k}, :);
        scatter(Tk.Age + (k-2)*dx, Tk.MBP_coverage, 42, colors(k,:), 'filled', ...
            'MarkerFaceAlpha', 0.65, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
        [yhat, lo, hi] = predictCurve(R, k, ages);
        if showCI && ~any(isnan(lo))
            fill([ages; flipud(ages)], [lo; flipud(hi)], colors(k,:), ...
                'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        end
        hLine(k) = plot(ages, yhat, '-', 'Color', colors(k,:), 'LineWidth', 2.5);
    end
    xlim(xl);
    set(gca, 'XTick', tickMonths, 'FontSize', 12, 'Box', 'on');
    xlabel('Age (months)', 'FontSize', 14, 'FontWeight', 'bold');
    ylabel('MBP coverage (%)', 'FontSize', 14, 'FontWeight', 'bold');
    title(ttl, 'FontSize', 15, 'FontWeight', 'bold');
    legend(hLine, regions, 'Location', 'northwest', 'FontSize', 12);
    text(0.98, 0.04, subtitleTxt, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', 10);
    grid on;
end

% ---------- linear LMM report (fitlme) ----------
function rep = reportModel(lme, label, regions, alpha)
    fprintf('\n========================================\n%s\n========================================\n', label);
    fprintf('Observations: %d   Slides: %d\n\n', lme.NumObservations, ...
        numel(categories(lme.Variables.Slide_ID)));
    disp(lme);
    fprintf('\n=== Fixed effects ===\n'); disp(lme.Coefficients);

    [psi, mse] = covarianceParameters(lme);
    fprintf('Slide random-intercept SD: %.4f | Residual SD: %.4f | ICC: %.4f\n', ...
        sqrt(psi{1}), sqrt(mse), psi{1}/(psi{1}+mse));
    fprintf('AIC: %.2f  BIC: %.2f  logLik: %.2f  R2 (ordinary): %.4f   [REML; use the ML table above to compare forms]\n', ...
        lme.ModelCriterion.AIC, lme.ModelCriterion.BIC, lme.LogLikelihood, lme.Rsquared.Ordinary);

    a = anova(lme);
    fprintf('\n=== ANOVA (fixed effects) ===\n'); disp(a);

    nm  = {'Region', 'Age_cont', 'Region:Age_cont'};
    lbl = {'Main effect of Region', 'Main effect of Age', 'Region x Age interaction'};
    anovaStr = '';
    for i = 1:3
        r = findTerm(a, nm{i});
        anovaStr = [anovaStr, sprintf('%s: F(%d,%d)=%.2f, p=%s', lbl{i}, ...
            a.DF1(r), a.DF2(r), a.FStat(r), fmtP(a.pValue(r))), newline]; %#ok<AGROW>
    end
    anovaStr = [anovaStr, sprintf('R2=%.2f', lme.Rsquared.Ordinary), newline];
    rep.anovaStr = anovaStr;

    % ---- Region-specific slopes (change in coverage per month) ----
    names = lme.CoefficientNames(:);
    beta  = fixedEffects(lme);
    Cv    = lme.CoefficientCovariance;
    nR = numel(regions);
    slopeStr = sprintf('Region-specific slopes (%% coverage per month; 95%% CI):%s', newline);
    fprintf('\n=== Region-specific age slopes (linear LMM) ===\n');
    for k = 1:nR
        H = slopeVec(names, regions, k);
        [p, ~, ~, df2] = coefTest(lme, H);
        est = H*beta; se = sqrt(H*Cv*H'); tc = tinv(1-alpha/2, df2);
        fprintf('%-5s slope=%8.4f  SE=%.4f  95%% CI [%.4f, %.4f]  p=%s\n', regions{k}, est, se, est-tc*se, est+tc*se, fmtP(p));
        slopeStr = [slopeStr, sprintf('%s: slope=%.4f (SE=%.4f), 95%% CI [%.4f, %.4f], p=%s', ...
            regions{k}, est, se, est-tc*se, est+tc*se, fmtP(p)), newline]; %#ok<AGROW>
    end
    slopeStr = [slopeStr, sprintf('Pairwise slope differences (unadjusted p; Bonferroni x3 in brackets):%s', newline)];
    fprintf('--- pairwise slope differences ---\n');
    pairs = nchoosek(1:nR, 2);
    for q = 1:size(pairs,1)
        i = pairs(q,1); j = pairs(q,2);
        H = slopeVec(names, regions, j) - slopeVec(names, regions, i);   % slope_j - slope_i
        [p, ~, ~, df2] = coefTest(lme, H);
        est = H*beta; se = sqrt(H*Cv*H'); tc = tinv(1-alpha/2, df2);
        pb = min(1, p*size(pairs,1));
        fprintf('%s - %s: diff=%8.4f  SE=%.4f  t(%g)=%.2f  p=%s [Bonf %s]\n', regions{j}, regions{i}, est, se, df2, est/se, fmtP(p), fmtP(pb));
        slopeStr = [slopeStr, sprintf('%s vs. %s: diff=%.4f (SE=%.4f), 95%% CI [%.4f, %.4f], t(%g)=%.2f, p=%s [Bonferroni %s]', ...
            regions{j}, regions{i}, est, se, est-tc*se, est+tc*se, df2, est/se, fmtP(p), fmtP(pb)), newline]; %#ok<AGROW>
    end
    rep.slopeStr = slopeStr;
end

function H = slopeVec(names, regions, k)
    % Contrast vector for the age slope of region k (reference region = regions{1})
    H = zeros(1, numel(names));
    H(strcmp(names, 'Age_cont')) = 1;
    if k > 1
        idx = strcmp(names, ['Region_' regions{k} ':Age_cont']) | ...
              strcmp(names, ['Age_cont:Region_' regions{k}]);
        assert(nnz(idx) == 1, 'Could not find interaction coefficient for %s.', regions{k});
        H(idx) = 1;
    end
    assert(nnz(strcmp(names, 'Age_cont')) == 1, 'Could not find Age_cont coefficient.');
end

function r = findTerm(a, term)
    parts = strsplit(term, ':');
    alt = strjoin(fliplr(parts), ':');
    r = find(strcmp(a.Term, term) | strcmp(a.Term, alt), 1);
    assert(~isempty(r), 'ANOVA term %s not found.', term);
end

function s = fmtP(p)
    if p < 0.0001, s = '<0.0001'; else, s = sprintf('%.4f', p); end
end
