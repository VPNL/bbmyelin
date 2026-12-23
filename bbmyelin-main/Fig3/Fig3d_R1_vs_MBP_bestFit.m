%% Fig. 3d -- best-fit R1 (Fig. 3c) vs. best-fit MBP coverage (Fig. 1c), full age range, log age axis
%                + statistics: age at 50% of the total rise for R1 and MBP, per region
%
% Left y-axis : R1 (s^-1), best-fit curve per region, solid line, 95% CI band
% Right y-axis: MBP coverage (%), best-fit curve per region, dashed line, 95% CI band
% The MBP axis spans the lowest-to-highest observed MBP value; the R1 axis runs from the
% lowest observed R1 value to 0.75 (just above where the fitted curves plateau), so the two
% trajectories can be compared on one normalised vertical scale.
% Region pairing (colour): Calc = V1 (purple), CoS = CoS (green), FG = mFus (pink).
% x-axis (log): age in days  =  (age in months + 1) * 31.5   (applied to R1 and MBP alike,
%               so birth = 31.5 days and both datasets share one axis).
%
%
% STATISTICS: for each region and measure, t50 = age at which the best-fit curve has completed
%   50% of its rise from its value at birth (age 0) to its plateau.
%     exponential  y = c + a*exp(k*t), k<0 :  t50 = ln(2)/(-k)
%     logistic     y = L/(1+exp(-k(t-t0)))  :  t50 = t0 - ln(1/p - 1)/k,  p = (1 + g0)/2,
%                                              g0 = 1/(1+exp(k*t0))  (baseline at birth)
%   95% CIs: delta method on the ML parameter covariance. Lag = t50(MBP) - t50(R1) per region,
%   Wald z-test (R1 and MBP come from different samples -> independent); a Wald chi-square
%   tests whether the lag differs across regions.
%
% Needs on the MATLAB path: Fig3bc.csv, Fig1_bc.csv, fitMixedCurve.m,
%                           predictMixedCurve.m, compareLayerModels.m
% Output: Fig3d_R1_vs_MBP_bestFit.(png|pdf|svg), Fig3d_model_choice.txt,
%         Fig3d_t50_stats.(txt|csv)

clear; clc; close all;

%% ---------------- Settings ----------------
MODEL_CRITERION = 'AIC';
N_STARTS        = 3;
DAYS_PER_MONTH  = 30.4375;     % converts the R1 ages (days) to months
AXIS_DAYS       = 31.5;        % x = (months + 1) * AXIS_DAYS
R1_REGIONS      = {'V1','CoS','mFus'};
MBP_REGIONS     = {'Calc','CoS','FG'};
COLORS          = [0.60 0.20 0.80; 0.20 0.80 0.40; 1.00 0.40 0.70];
TICK_DAYS       = [30 100 300 1000 3000 10000];
R1_YMAX         = 0.75;        % top of the R1 axis (the fitted curves plateau near 0.69)

%% ---------------- R1 (Fig. 3c): all ages ----------------
o = detectImportOptions('Fig3bc.csv');  o = setvartype(o, 'Region', 'string');
R = readtable('Fig3bc.csv', o);
R = R(:, {'Subject','Age_days','Region','R1'});
R = R(~isnan(R.R1) & ~isnan(R.Age_days), :);
R.Age     = R.Age_days / DAYS_PER_MONTH;
R.Region  = categorical(string(R.Region), R1_REGIONS);
R.Subject = categorical(R.Subject);
assert(~any(isundefined(R.Region)), 'Unexpected R1 Region labels.');

%% ---------------- MBP (Fig. 1c): all ages ----------------
o = detectImportOptions('Fig1_bc.csv');  o = setvartype(o, 'Slide_number', 'string');
M = readtable('Fig1_bc.csv', o);
M = M(:, {'MBP_coverage','Slide_number','Region','Age'});
M = M(~isnan(M.MBP_coverage) & ~isnan(M.Age), :);
assert(~any(ismissing(M.Slide_number)), 'Missing Slide_number values.');
M.Region   = categorical(string(M.Region), MBP_REGIONS);
M.Slide_ID = categorical(string(M.Age) + "_" + M.Slide_number);
assert(~any(isundefined(M.Region)) && ~any(isundefined(M.Slide_ID)), 'Undefined Region / Slide_ID.');

%% ---------------- Best-fit models ----------------
[bestR, nameR, ~, txtR] = compareLayerModels(R.Age, R.R1, R.Subject, double(R.Region), ...
    'R1, whole age range (Fig. 3c)', R1_REGIONS, MODEL_CRITERION, N_STARTS, 'Region');
[bestM, nameM, ~, txtM] = compareLayerModels(M.Age, M.MBP_coverage, M.Slide_ID, double(M.Region), ...
    'MBP coverage, whole age range (Fig. 1c)', MBP_REGIONS, MODEL_CRITERION, N_STARTS, 'Region');
fid = fopen('Fig3d_model_choice.txt', 'w');
fprintf(fid, '%s\n%s\n', txtR, txtM);  fclose(fid);

%% ---------------- Statistics: age at 50% of the total rise ----------------
assert(~isempty(bestR.cov) && ~isempty(bestM.cov), 'No parameter covariance (Hessian not positive definite).');
[tR, CR] = t50AllRegions(bestR);
[tM, CM] = t50AllRegions(bestM);
d  = tM - tR;                       % lag in months, MBP minus R1
Cd = CM + CR;                       % independent samples
sd = sqrt(diag(Cd));
z  = d ./ sd;
p  = 2 * (1 - normcdf(abs(z)));
pB = min(p * 3, 1);

Cc   = [1 -1 0; 0 1 -1];            % lag equal across regions?
chi  = (Cc * d)' * ((Cc * Cd * Cc') \ (Cc * d));
pChi = 1 - chi2cdf(chi, 2);

seR = sqrt(diag(CR));  seM = sqrt(diag(CM));
lines = strings(0, 1);
lines(end+1) = sprintf('Age at 50%% of the total rise (months; 95%% CI = est +/- 1.96 SE, delta method)');
lines(end+1) = sprintf('R1: best fit = %s;  MBP: best fit = %s', nameR, nameM);
rows = table();
for r = 1:3
    lines(end+1) = sprintf('%s / %s: R1 t50 = %.2f [%.2f, %.2f] mo (%.0f days); MBP t50 = %.2f [%.2f, %.2f] mo (%.0f days)', ...
        MBP_REGIONS{r}, R1_REGIONS{r}, tR(r), tR(r)-1.96*seR(r), tR(r)+1.96*seR(r), tR(r)*DAYS_PER_MONTH, ...
        tM(r), tM(r)-1.96*seM(r), tM(r)+1.96*seM(r), tM(r)*DAYS_PER_MONTH); %#ok<AGROW>
    lines(end+1) = sprintf('   lag (MBP - R1) = %.2f [%.2f, %.2f] mo, z = %.2f, p = %s (Bonferroni x3: %s)', ...
        d(r), d(r)-1.96*sd(r), d(r)+1.96*sd(r), z(r), fmtP(p(r)), fmtP(pB(r))); %#ok<AGROW>
    rows = [rows; table(string(R1_REGIONS{r}), string(MBP_REGIONS{r}), tR(r), seR(r), tM(r), seM(r), ...
        d(r), sd(r), z(r), p(r), pB(r), 'VariableNames', {'R1Region','MBPRegion','t50_R1_mo','SE_R1', ...
        't50_MBP_mo','SE_MBP','Lag_mo','SE_Lag','z','p','p_Bonferroni'})]; %#ok<AGROW>
end
lines(end+1) = sprintf('Lag differs across regions: Wald chi2(2) = %.2f, p = %s', chi, fmtP(pChi));
disp(strjoin(lines, newline));
writetable(rows, 'Fig3d_t50_stats.csv');
fid = fopen('Fig3d_t50_stats.txt', 'w'); fprintf(fid, '%s\n', strjoin(lines, newline)); fclose(fid);


%% ---------------- Plot ----------------
fig = figure('Position', [100 100 860 560], 'Color', 'w');
try, theme(fig, 'light'); catch, end %#ok<NOCOM>
ax = axes(fig);  hold(ax, 'on');
xfun = @(months) (months + 1) * AXIS_DAYS;
xsR = linspace(0, max(R.Age), 400)';
xsM = linspace(0, max(M.Age), 400)';

yyaxis(ax, 'left');
for r = 1:3
    [y, lo, hi] = predictMixedCurve(bestR, r, xsR);
    if ~any(isnan(lo))
        fill(ax, [xfun(xsR); flipud(xfun(xsR))], [lo; flipud(hi)], COLORS(r, :), ...
            'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    plot(ax, xfun(xsR), y, '-', 'Color', COLORS(r, :), 'LineWidth', 3, 'HandleVisibility', 'off');
end
ylabel(ax, 'R1 (s^{-1})');
ylim(ax, [min(R.R1) R1_YMAX]);
ax.YAxis(1).Color = 'k';

yyaxis(ax, 'right');
for r = 1:3
    [y, lo, hi] = predictMixedCurve(bestM, r, xsM);
    if ~any(isnan(lo))
        fill(ax, [xfun(xsM); flipud(xfun(xsM))], [lo; flipud(hi)], COLORS(r, :), ...
            'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    plot(ax, xfun(xsM), y, '--', 'Color', COLORS(r, :), 'LineWidth', 3, 'HandleVisibility', 'off');
end
ylabel(ax, 'MBP coverage (%)');
ylim(ax, [min(M.MBP_coverage) max(M.MBP_coverage)]);
ax.YAxis(2).Color = 'k';

set(ax, 'XScale', 'log', 'XLim', [xfun(0) * 0.9, xfun(max(R.Age)) * 1.1], ...
    'XTick', TICK_DAYS, 'XTickLabel', arrayfun(@num2str, TICK_DAYS, 'UniformOutput', false), ...
    'Color', 'w', 'XColor', 'k', 'Box', 'off', 'FontSize', 13, 'LineWidth', 1);
xlabel(ax, 'Age (days; (months + 1) \times 31.5)');
title(ax, sprintf('R1 (%s fit, solid) vs. MBP coverage (%s fit, dashed)', nameR, nameM));
ax.Title.Color = 'k'; ax.XLabel.Color = 'k';

% legend: region colours + line styles (dummy handles)
yyaxis(ax, 'left');
h = gobjects(1, 5);
for r = 1:3
    h(r) = plot(ax, NaN, NaN, '-', 'Color', COLORS(r, :), 'LineWidth', 3);
end
h(4) = plot(ax, NaN, NaN, '-',  'Color', 'k', 'LineWidth', 2);
h(5) = plot(ax, NaN, NaN, '--', 'Color', 'k', 'LineWidth', 2);
legend(ax, h, {'V1 / Calc', 'CoS', 'mFus / FG', 'R1 (left axis)', 'MBP (right axis)'}, ...
    'Location', 'southeast', 'Box', 'off', 'TextColor', 'k');
hold(ax, 'off');

set(fig, 'InvertHardcopy', 'off');
base = 'Fig3d_R1_vs_MBP_bestFit';
exportgraphics(fig, [base '.png'], 'Resolution', 300, 'BackgroundColor', 'w');
exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'w');
try
    print(fig, [base '.svg'], '-dsvg');
catch ME
    warning('SVG export failed (%s). Use the PDF instead.', ME.message);
end
fprintf('\nDone. Outputs written to %s\n', pwd);

%% =============== local functions ===============
function [t, C] = t50AllRegions(best)
    nG = best.nG;  n = best.M.n;  nth = numel(best.theta);
    t = zeros(nG, 1);  G = zeros(nG, nth);
    for g = 1:nG
        ii = (g-1)*n + (1:n);
        f = @(th) t50FromTheta(best.M, th(ii), best.scale);
        t(g) = f(best.theta);
        for j = ii
            h = 1e-6 * max(abs(best.theta(j)), 1);
            tp = best.theta;  tp(j) = tp(j) + h;
            tm = best.theta;  tm(j) = tm(j) - h;
            G(g, j) = (f(tp) - f(tm)) / (2*h);
        end
    end
    C = G * best.cov * G';
end

function t = t50FromTheta(M, th, scale)
    pm = th(:)' .* M.mult(scale);                 % parameters in months / original units
    switch M.name
        case 'exponential'
            k = pm(3);
            if k >= 0, t = NaN; return; end       % no plateau
            t = log(2) / (-k);
        case 'logistic'
            k = pm(2);  t0 = pm(3);
            g0 = 1 / (1 + exp(k*t0));
            pp = (1 + g0) / 2;
            t  = t0 - log(1/pp - 1) / k;
        otherwise
            error('t50 is defined for the exponential and logistic models only (best fit was %s).', M.name);
    end
end

function s = fmtP(p)
    if p < 0.0001
        s = '<0.0001';
    else
        s = sprintf('%.4f', p);
    end
end
