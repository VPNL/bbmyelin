%% Fig. 1d  --  MBP coverage by cortical LAYER vs. age (continuous), model comparison, best-fit plot
%
% Layer analogue of Fig1bc_continuousAge.m (Fig1d.m is left untouched).
%
%   * Age (months) is a CONTINUOUS predictor.
%   * Two age ranges: 0-6 months (no confidence intervals in the plot) and
%     the whole range, 0-300 months.
%   * Three functional forms are fit to each range, with a separate set of
%     parameters for every Region x Layer combination (3 regions x 3 layers
%     = 9 curves) and a random intercept per slide (same random-effects
%     structure for all forms, ML estimation):
%         linear       y = b0 + b1*t
%         exponential  y = c + a*exp(k*t)        (growth if k>0, saturating if k<0)
%         logistic     y = L / (1 + exp(-k*(t - t0)))      (sigmoid)
%   * Models are compared with AIC, BIC and log-likelihood; ONLY the best
%     model (lowest AIC, see MODEL_CRITERION) is plotted: one panel per layer,
%     one curve per region, individual sections as points.
%   * For the best model, likelihood-ratio tests ask whether LAYERS differ
%     (9 curves vs. one curve per region) and whether REGIONS differ
%     (9 curves vs. one curve per layer).
%   * The linear mixed model (fitlme, REML) with Region x Layer x Age is still
%     reported (ANOVA) for the manuscript's linear statistics.
%   * Random intercept is per slide AND age (Slide_ID = Age_Slide_number).
%     Slide_number is read as TEXT: 24 rows have labels such as '4mo_101',
%     which the default import turns into NaN (rows would silently be dropped).
%
% Likelihood for the nonlinear forms (exact; random intercept is additive):
%     y_ij = f_group(t_ij; theta) + u_i + e_ij,  u_i ~ N(0,su^2),  e_ij ~ N(0,se^2)
% maximised with fminsearch (no Optimization Toolbox needed). With 9 curves the
% parameters are updated block-by-block (one curve at a time, then the variance
% parameters) until the likelihood stops improving. For the linear form this
% reproduces the ML log-likelihood of fitlme.
%
% Data: Fig1_d.csv (same folder).   MATLAB R2024b (Statistics Toolbox).

clear; clc; close all;
lme_dump([], '', 'Fig1d');   % start a fresh <prefix>_LMM_displays.txt

%% ------------------------- Settings ------------------------------------
INFANT_MAX_AGE  = 6;                    % months; 0-6 month range
MODEL_CRITERION = 'AIC';                % 'AIC' or 'BIC': picks the model to plot
MODEL_NAMES     = {'linear','exponential','logistic'};
N_STARTS        = 3;                    % optimizer start points per nonlinear fit
REGIONS         = {'Calc','CoS','FG'};
LAYERS          = {'superficial','middle','deep'};   % pial surface -> white matter
COLORS          = [0.6 0.2 0.8;  ...    % Calc  purple
                   0.2 0.8 0.4;  ...    % CoS   green
                   1.0 0.4 0.7];        % FG    pink
ALPHA           = 0.05;
TICKS_INFANT    = 0:1:6;                % months
TICKS_ALL       = [0 6 24 108 300];     % months

%% ------------------------- Load and prepare ----------------------------
% Slide_number MUST be read as text (see header).
opts = detectImportOptions('Fig1_d.csv');
opts = setvartype(opts, 'Slide_number', 'string');
data = readtable('Fig1_d.csv', opts);
data = data(:, {'MBP_coverage','Slide_number','Region','Layer','Age','Age_group'});
data = data(~isnan(data.MBP_coverage) & ~isnan(data.Age), :);
assert(~any(ismissing(data.Slide_number)), 'Missing Slide_number values after import.');

data.Slide_number = string(data.Slide_number);
data.Region       = categorical(string(data.Region), REGIONS);
data.Layer        = categorical(string(data.Layer),  LAYERS);
data.Age_group    = categorical(string(data.Age_group));
data.Slide_ID     = categorical(string(data.Age) + "_" + data.Slide_number);
assert(~any(isundefined(data.Slide_ID)) && ~any(isundefined(data.Region)) && ~any(isundefined(data.Layer)), ...
    'Undefined Slide_ID / Region / Layer values.');
data.Age_cont     = data.Age;                       % months

infant = data(data.Age <= INFANT_MAX_AGE, :);
infant.Slide_ID = removecats(infant.Slide_ID);

fprintf('Full range : %d section-layer measurements (%d sections), %d slides, ages %g-%g months\n', ...
    height(data), height(data)/numel(LAYERS), numel(categories(data.Slide_ID)), min(data.Age), max(data.Age));
fprintf('0-%g months: %d section-layer measurements (%d sections), %d slides\n\n', INFANT_MAX_AGE, ...
    height(infant), height(infant)/numel(LAYERS), numel(categories(infant.Slide_ID)));
disp(groupsummary(data, {'Age','Region','Layer'}));

ranges(1).label = sprintf('Fig. 1d: 0-%g months', INFANT_MAX_AGE);
ranges(1).short = sprintf('Myelin coverage by layer, 0-%g months', INFANT_MAX_AGE);
ranges(1).T     = infant;
ranges(1).file  = 'Fig1d_MBP_0-6mo_bestFit';
ranges(1).xlim  = [-0.3 INFANT_MAX_AGE+0.3];
ranges(1).ticks = TICKS_INFANT;
ranges(1).showCI = false;   % no confidence intervals for the 0-6 month plot
ranges(2).label = 'Fig. 1d: whole age range (0-300 months)';
ranges(2).short = 'Myelin coverage by layer, 0-300 months';
ranges(2).T     = data;
ranges(2).file  = 'Fig1d_MBP_allAges_bestFit';
ranges(2).xlim  = [-5 max(data.Age)+10];
ranges(2).ticks = TICKS_ALL;
ranges(2).showCI = true;    % 95% CI band around the best-fit curves

%% -------------- Linear mixed model (fitlme, REML): manuscript stats ----
formula = 'MBP_coverage ~ Region * Layer * Age_cont + (1|Slide_ID)';
linRep = cell(1, numel(ranges));
for ri = 1:numel(ranges)
    lme = fitlme(ranges(ri).T, formula, 'FitMethod', 'REML');
    lme_dump(lme, ['Fig 1d: ' ranges(ri).label], 'Fig1d');
    linRep{ri} = reportModel(lme, ['LINEAR LMM (REML), ' upper(ranges(ri).label)]);
end

%% -------------------- Compare functional forms -------------------------
% Same data, same random-effects structure, ML estimation -> AIC/BIC comparable.
compTbl = table();
best    = cell(1, numel(ranges));
lrtStr  = cell(1, numel(ranges));
compStr = cell(1, numel(ranges));

for ri = 1:numel(ranges)
    T = ranges(ri).T;
    fprintf('\n========================================================\n');
    fprintf('MODEL COMPARISON - %s  (%d section-layer measurements, %d sections)\n', ...
        ranges(ri).label, height(T), height(T)/numel(LAYERS));
    fprintf('========================================================\n');

    fits = cell(1, numel(MODEL_NAMES));
    for mi = 1:numel(MODEL_NAMES)
        fprintf('Fitting %-12s ... ', MODEL_NAMES{mi});
        fits{mi} = fitMixedCurve(T, MODEL_NAMES{mi}, 'region_layer', N_STARTS);
        fprintf('logLik=%9.2f  AIC=%9.2f  BIC=%9.2f  (%d parameters)\n', ...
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
    closeModels = MODEL_NAMES(dAIC < 2);
    if numel(closeModels) > 1
        fprintf('NOTE: models within 2 AIC units of the best: %s (not clearly distinguishable).\n', ...
            strjoin(closeModels, ', '));
    end

    compTbl = [compTbl; table(repmat({ranges(ri).short}, numel(MODEL_NAMES), 1), MODEL_NAMES(:), ...
        K(:), AIC(:), BIC(:), LL(:), dAIC(:), w(:), bestTxt, ...
        'VariableNames', {'Measure','Model','nParameters','AIC','BIC','LogLikelihood','dAIC','AkaikeWeight','BestFit'})]; %#ok<AGROW>

    best{ri} = fits{ib};
    bm = MODEL_NAMES{ib};
    fprintf('\nBest model by %s: %s\n', MODEL_CRITERION, bm);

    % Do layers / regions differ?  9 curves vs. fewer shared curves (nested LRTs)
    byRegion = fitMixedCurve(T, bm, 'region', N_STARTS);   % same curve in every layer
    byLayer  = fitMixedCurve(T, bm, 'layer',  N_STARTS);   % same curve in every region
    c1 = 2*(best{ri}.LL - byRegion.LL); d1 = best{ri}.k - byRegion.k;
    c2 = 2*(best{ri}.LL - byLayer.LL);  d2 = best{ri}.k - byLayer.k;
    lrtStr{ri} = sprintf(['Layer effect (Region x Layer curves vs. one %s curve per region): LRT chi2(%d)=%.2f, p=%s', newline, ...
                          'Region effect (Region x Layer curves vs. one %s curve per layer): LRT chi2(%d)=%.2f, p=%s'], ...
        bm, d1, c1, fmtP(1 - chi2cdf(max(c1,0), d1)), bm, d2, c2, fmtP(1 - chi2cdf(max(c2,0), d2)));
    fprintf('%s\n', lrtStr{ri});

    fprintf('\nBest-model parameters (original units; SE from numerical Hessian):\n%s', paramText(best{ri}, REGIONS, LAYERS));

    cs = sprintf('%s%s', ranges(ri).label, newline);
    for mi = 1:numel(MODEL_NAMES)
        cs = [cs, sprintf('  %-12s k=%d, logLik=%.2f, AIC=%.2f, BIC=%.2f, dAIC=%.2f  %s', MODEL_NAMES{mi}, ...
            K(mi), LL(mi), AIC(mi), BIC(mi), dAIC(mi), bestTxt{mi}), newline]; %#ok<AGROW>
    end
    compStr{ri} = [cs, 'Best model (', MODEL_CRITERION, '): ', bm, newline, lrtStr{ri}, newline, ...
        paramText(best{ri}, REGIONS, LAYERS)];
end

writetable(compTbl, 'MBP_layer_model_comparison_Fig1d.csv');
fprintf('\nModel comparison saved to MBP_layer_model_comparison_Fig1d.csv\n');

%% ------------------------- Plot ONLY the best model --------------------
for ri = 1:numel(ranges)
    ttl = sprintf('%s: best fit = %s', ranges(ri).short, best{ri}.M.name);
    fig = plotBestByLayer(ranges(ri).T, best{ri}, REGIONS, LAYERS, COLORS, ranges(ri).xlim, ...
        ranges(ri).ticks, ttl, ranges(ri).showCI);
    exportgraphics(fig, [ranges(ri).file '.png'], 'Resolution', 300);
    exportgraphics(fig, [ranges(ri).file '.pdf'], 'ContentType', 'vector');
end

%% ------------------------- Supplemental table text ---------------------
statStr = ['MODEL COMPARISON (ML; separate parameters for each Region x Layer; random intercept per slide):', newline, ...
    compStr{1}, newline, compStr{2}, newline, ...
    'LINEAR MIXED MODEL (REML): MBP coverage ~ Region * Layer * Age (continuous, months) + (1|slide)', newline, ...
    sprintf('0-%g months (%d section-layer measurements, %d slides):', INFANT_MAX_AGE, height(infant), numel(categories(infant.Slide_ID))), newline, ...
    linRep{1}.anovaStr, newline, ...
    sprintf('Whole age range (%d section-layer measurements, %d slides):', height(data), numel(categories(data.Slide_ID))), newline, ...
    linRep{2}.anovaStr];

supp = table({'Fig. 1d'}, {'MBP coverage (%) by layer in Calc, CoS, and FG across age'}, {statStr}, ...
    'VariableNames', {'Supplemental_Fig','Measure','Statistical_test'});
writetable(supp, 'MBP_Layer_Supplemental_Table_continuousAge.csv');

fid = fopen('MBP_Layer_Supplemental_Table_continuousAge.txt', 'w');
fprintf(fid, '%s', ['SUPPLEMENTAL TABLE - MBP coverage by layer (Fig. 1d), continuous age', newline, newline, ...
    'Statistical tests:', newline, statStr, newline]);
fclose(fid);

fprintf('\n%s\n', statStr);
fprintf('\n=== Outputs written to %s ===\n', pwd);
fprintf('  Fig1d_MBP_0-6mo_bestFit.(png|pdf), Fig1d_MBP_allAges_bestFit.(png|pdf)\n');
fprintf('  MBP_layer_model_comparison_Fig1d.csv   (-> Supplemental Table S5A)\n');
fprintf('  MBP_Layer_Supplemental_Table_continuousAge.(csv|txt)\n');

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

% ---------- grouping of observations into curves ----------
function [g, nG] = groupIndex(T, by)
    nReg = numel(categories(T.Region));  nLay = numel(categories(T.Layer));
    r = double(T.Region);  l = double(T.Layer);
    switch by
        case 'region_layer', g = (r-1)*nLay + l;  nG = nReg*nLay;   % Calc-sup, Calc-mid, Calc-deep, CoS-sup, ...
        case 'region',       g = r;               nG = nReg;
        case 'layer',        g = l;               nG = nLay;
        otherwise,           g = ones(height(T), 1);  nG = 1;
    end
end

% ---------- mixed-effects fit by exact marginal ML ----------
function R = fitMixedCurve(T, modelName, groupBy, nStarts)
    M      = getModel(modelName);
    scale  = max(T.Age);
    ts     = T.Age / scale;
    y      = T.MBP_coverage;
    slideIdx = grp2idx(T.Slide_ID);
    [grp, nG] = groupIndex(T, groupBy);
    n = M.n;  nth = nG*n + 2;

    obj  = @(th) negLL(th, M, grp, ts, y, slideIdx, nG);
    opts = optimset('MaxFunEvals', 1e4, 'MaxIter', 1e4, 'TolX', 1e-9, 'TolFun', 1e-12, 'Display', 'off');
    if strcmp(modelName, 'linear'), nS = 1; else, nS = nStarts; end

    bestF = Inf;  bestTh = [];
    for s = 1:nS
        th = [];
        for g = 1:nG
            idx = grp == g;
            S = M.start(ts(idx), y(idx));
            th = [th, S(min(s, size(S,1)), :)]; %#ok<AGROW>
        end
        th = [th, log(2), log(2)];                       % log SD(slide), log SD(residual)
        f = obj(th);
        for sweep = 1:60                                 % block-coordinate sweeps
            fOld = f;
            for b = 1:(nG + 1)
                if b <= nG, ii = (b-1)*n + (1:n); else, ii = nth-1:nth; end
                for rep = 1:2
                    sub = @(x) obj(putBlock(th, ii, x));
                    [x, f] = fminsearch(sub, th(ii), opts);
                    th(ii) = x;
                end
            end
            if fOld - f < 1e-7, break; end
        end
        if f < bestF, bestF = f; bestTh = th; end
    end

    R.M = M;  R.scale = scale;  R.nG = nG;  R.groupBy = groupBy;
    R.theta = bestTh;  R.nll = bestF;  R.LL = -bestF;
    R.k = numel(bestTh);  nObs = height(T);
    R.AIC = 2*R.k + 2*bestF;  R.BIC = R.k*log(nObs) + 2*bestF;

    % Wald covariance from the numerical Hessian (NaN if not positive definite)
    H = numHessian(@(th) negLL(th, M, grp, ts, y, slideIdx, nG), bestTh);
    [~, flag] = chol((H + H')/2);
    if flag == 0
        R.cov = inv((H + H')/2);  R.se = sqrt(diag(R.cov))';
    else
        R.cov = [];  R.se = NaN(size(bestTh));
        warning('Hessian not positive definite for %s (%s); no SE/CI for this fit.', modelName, groupBy);
    end
end

function th = putBlock(th, ii, x)
    th(ii) = x;
end

function v = negLL(th, M, grp, ts, y, slideIdx, nG)
    n   = M.n;
    su2 = exp(2*th(end-1));  se2 = exp(2*th(end));
    mu  = zeros(size(y));
    for g = 1:nG
        idx = grp == g;
        mu(idx) = M.f(th((g-1)*n + (1:n)), ts(idx));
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

function [yhat, lo, hi] = predictCurve(R, g, ages)
    % Fixed-effects (population) curve for curve g with 95% Wald CI (delta method)
    n = R.M.n;  ii = (g-1)*n + (1:n);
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

function s = paramText(R, regions, layers)
    n = R.M.n;  mult = R.M.mult(R.scale);  s = '';
    labels = cell(R.nG, 1);
    switch R.groupBy
        case 'region_layer'
            q = 0;
            for r = 1:numel(regions)
                for l = 1:numel(layers)
                    q = q + 1;  labels{q} = [regions{r} ', ' layers{l}];
                end
            end
        case 'region', labels = regions(:);
        case 'layer',  labels = layers(:);
        otherwise,     labels = {'All'};
    end
    for g = 1:R.nG
        ii = (g-1)*n + (1:n);
        ps = R.theta(ii).*mult;  se = R.se(ii).*mult;
        parts = cell(1, n);
        for j = 1:n
            parts{j} = sprintf('%s = %.4g (SE %.3g)', R.M.names{j}, ps(j), se(j));
        end
        s = [s, '  ', labels{g}, ': ', strjoin(parts, '; '), newline]; %#ok<AGROW>
    end
    s = [s, sprintf('  Slide random-intercept SD = %.3f; residual SD = %.3f', ...
        exp(R.theta(end-1)), exp(R.theta(end))), newline];
end

% ---------- plotting: one panel per layer, one curve per region ----------
function fig = plotBestByLayer(T, R, regions, layers, colors, xl, tickMonths, ttl, showCI)
    % Individual sections (points) + best-model curve per region in each layer
    % (95% CI band if showCI). Points are nudged slightly along x by region
    % (display only) so regions at the same age do not overlap.
    nL = numel(layers);
    fig = figure('Position', [100 100 1500 560], 'Color', 'w');
    tl = tiledlayout(1, nL, 'TileSpacing', 'compact', 'Padding', 'compact');
    dx = 0.012 * diff(xl);
    ages = linspace(min(T.Age), max(T.Age), 300)';
    ymax = max(T.MBP_coverage) * 1.08;
    for li = 1:nL
        nexttile; hold on;
        hLine = gobjects(numel(regions), 1);
        for k = 1:numel(regions)
            sel = T.Region == regions{k} & T.Layer == layers{li};
            scatter(T.Age(sel) + (k-2)*dx, T.MBP_coverage(sel), 36, colors(k,:), 'filled', ...
                'MarkerFaceAlpha', 0.65, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
            g = (k-1)*nL + li;
            [yhat, lo, hi] = predictCurve(R, g, ages);
            if showCI && ~any(isnan(lo))
                fill([ages; flipud(ages)], [lo; flipud(hi)], colors(k,:), ...
                    'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            end
            hLine(k) = plot(ages, yhat, '-', 'Color', colors(k,:), 'LineWidth', 2.2);
        end
        xlim(xl);  ylim([0 ymax]);
        set(gca, 'XTick', tickMonths, 'FontSize', 11, 'Box', 'on');
        xlabel('Age (months)', 'FontSize', 12, 'FontWeight', 'bold');
        if li == 1, ylabel('MBP coverage (%)', 'FontSize', 12, 'FontWeight', 'bold'); end
        title(layers{li}, 'FontSize', 13, 'FontWeight', 'bold');
        legend(hLine, regions, 'Location', 'northwest', 'FontSize', 11);
        grid on;
    end
    title(tl, ttl, 'FontSize', 15, 'FontWeight', 'bold');
end

% ---------- linear LMM report (fitlme) ----------
function rep = reportModel(lme, label)
    fprintf('\n========================================\n%s\n========================================\n', label);
    fprintf('Observations: %d   Slides: %d\n\n', lme.NumObservations, ...
        numel(categories(lme.Variables.Slide_ID)));
    disp(lme);

    [psi, mse] = covarianceParameters(lme);
    fprintf('Slide random-intercept SD: %.4f | Residual SD: %.4f | ICC: %.4f\n', ...
        sqrt(psi{1}), sqrt(mse), psi{1}/(psi{1}+mse));
    fprintf('AIC: %.2f  BIC: %.2f  logLik: %.2f  R2 (ordinary): %.4f   [REML; use the ML table below to compare forms]\n', ...
        lme.ModelCriterion.AIC, lme.ModelCriterion.BIC, lme.LogLikelihood, lme.Rsquared.Ordinary);

    a = anova(lme);
    fprintf('\n=== ANOVA (fixed effects) ===\n'); disp(a);

    nm  = {'Age_cont', 'Region', 'Layer', 'Region:Age_cont', 'Layer:Age_cont', 'Region:Layer', 'Region:Layer:Age_cont'};
    lbl = {'Age (continuous)', 'Region', 'Layer', 'Age x Region', 'Age x Layer', 'Region x Layer', 'Age x Region x Layer'};
    anovaStr = '';
    for i = 1:numel(nm)
        r = findTerm(a, nm{i});
        anovaStr = [anovaStr, sprintf('%s: F(%d,%d)=%.2f, p=%s', lbl{i}, ...
            a.DF1(r), a.DF2(r), a.FStat(r), fmtP(a.pValue(r))), newline]; %#ok<AGROW>
    end
    anovaStr = [anovaStr, sprintf('R2=%.2f', lme.Rsquared.Ordinary)];
    fprintf('\n%s\n', anovaStr);
    rep.anovaStr = anovaStr;
end

function r = findTerm(a, term)
    want = sort(strsplit(term, ':'));
    r = [];
    for i = 1:numel(a.Term)
        have = sort(strsplit(char(a.Term{i}), ':'));
        if isequal(have, want), r = i; break; end
    end
    assert(~isempty(r), 'ANOVA term %s not found.', term);
end

function s = fmtP(p)
    if p < 0.0001, s = '<0.0001'; else, s = sprintf('%.4f', p); end
end
