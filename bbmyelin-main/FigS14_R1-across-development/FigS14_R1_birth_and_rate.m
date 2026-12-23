%% Fig. S14 -- Changes to R1 across development (in vivo, longitudinal)
%
% (a) R1 vs. log10(age) from birth to 15 months, one line per region (95% CI band); axis starts at 10 days
% (b) R1 at birth (dot = estimate, bars = 95% CI) = intercept of the line of fit in (a) (log10(age in days) = 0), per region
% (c) Rate of change of R1 from birth to 15 months = slope of the line of fit in (a), per region
%
% Model (REML): R1 ~ Region * Log_age + (1|Subject), Log_age = log10(Age_days),
% infants only (Age_days < 450, i.e. up to 15 months). Per-region intercepts and slopes
% come from the equivalent cell-means model  R1 ~ -1 + Region + Region:Log_age + (1|Subject)
% so every estimate has its own SE and 95% CI. Pairwise differences use coefTest.
%
% Input : Fig3bc.csv (Subject, Age_days, Age_group, Region, R1, Log_age)
% Output: FigS14_R1_birth_and_rate.(png|pdf|svg), FigS14_stats.(csv|txt)

clear; clc; close all;
lme_dump([], '', 'FigS14');   % start a fresh <prefix>_LMM_displays.txt

%% ---------------- Settings ----------------
DATA_FILE   = 'Fig3bc.csv';
MAX_DAYS    = 450;                               % infant subset used in Fig. 3b
REGIONS     = {'V1', 'mFus', 'CoS'};             % order shown in the figure
LABELS      = {'Calc', 'FG', 'CoS'};
COLORS      = [0.60 0.20 0.80;                   % Calc purple
               1.00 0.40 0.70;                   % FG pink
               0.20 0.80 0.40];                  % CoS green

%% ---------------- Load ----------------
opts = detectImportOptions(DATA_FILE);
opts = setvartype(opts, 'Region', 'string');
T = readtable(DATA_FILE, opts);
T = T(:, {'Subject', 'Age_days', 'Region', 'R1'});
T = T(~isnan(T.R1) & ~isnan(T.Age_days) & T.Age_days < MAX_DAYS, :);
T.Log_age = log10(T.Age_days);
T.Subject = categorical(T.Subject);
T.Region  = categorical(string(T.Region), REGIONS);
assert(~any(isundefined(T.Region)), 'Unexpected Region labels.');
nSub = numel(categories(removecats(T.Subject)));
fprintf('%d observations, %d participants, %.0f-%.0f days\n', height(T), nSub, ...
    min(T.Age_days), max(T.Age_days));

%% ---------------- Models ----------------
lmeFull = fitlme(T, 'R1 ~ Region * Log_age + (1|Subject)', 'FitMethod', 'REML');
lme_dump(lmeFull, 'S14 ANOVA model', 'FigS14');
A = anova(lmeFull);
nR = numel(REGIONS);
for r = 1:nR
    T.(sprintf('c%d', r)) = double(T.Region == REGIONS{r});
    T.(sprintf('s%d', r)) = T.(sprintf('c%d', r)) .* T.Log_age;
end
lmeCell = fitlme(T, 'R1 ~ -1 + c1 + c2 + c3 + s1 + s2 + s3 + (1|Subject)', 'FitMethod', 'REML');
lme_dump(lmeCell, 'S14 per-region intercept and slope model', 'FigS14');
nm = lmeCell.CoefficientNames;
beta = lmeCell.Coefficients.Estimate;
ci = coefCI(lmeCell);
se = lmeCell.Coefficients.SE;
dfc = lmeCell.Coefficients.DF;
iInt = zeros(1, nR);  iSlp = zeros(1, nR);
for r = 1:nR
    iInt(r) = find(strcmp(nm, sprintf('c%d', r)));
    iSlp(r) = find(strcmp(nm, sprintf('s%d', r)));
end

lines = strings(0, 1);  rows = table();
lines(end+1, 1) = sprintf('Fig. S14: R1 ~ Region * log10(Age_days) + (1|Subject), REML; %d obs, %d participants, ages %.0f-%.0f days; R2=%.2f', ...
    height(T), nSub, min(T.Age_days), max(T.Age_days), lmeFull.Rsquared.Ordinary);
for k = 1:height(A)
    if strcmp(char(A.Term(k)), '(Intercept)'), continue; end
    lines(end+1, 1) = sprintf('   %-18s F(%d,%d)=%.2f, p=%s', char(A.Term(k)), A.DF1(k), A.DF2(k), ...
        A.FStat(k), fmtP(A.pValue(k))); %#ok<SAGROW>
    rows = [rows; table("ANOVA", string(A.Term(k)), "", A.FStat(k), A.DF1(k), A.DF2(k), A.pValue(k), ...
        NaN, NaN, NaN, 'VariableNames', {'Panel','Term','Region','F_or_t','DF1','DF2','p','Estimate','CI_low','CI_high'})]; %#ok<AGROW>
end
for pnl = 1:2
    if pnl == 1, idx = iInt;  nmP = 'b: R1 at birth (intercept)';
    else,        idx = iSlp;  nmP = 'c: R1 rate of change (slope per log10 day)';
    end
    lines(end+1, 1) = nmP; %#ok<SAGROW>
    for r = 1:nR
        t = beta(idx(r)) / se(idx(r));
        lines(end+1, 1) = sprintf('   %-5s %.4f (SE %.4f), 95%% CI [%.4f, %.4f], t(%d)=%.2f', LABELS{r}, ...
            beta(idx(r)), se(idx(r)), ci(idx(r), 1), ci(idx(r), 2), dfc(idx(r)), t); %#ok<SAGROW>
        rows = [rows; table(string(nmP), "estimate", string(LABELS{r}), t, dfc(idx(r)), NaN, ...
            2 * tcdf(-abs(t), dfc(idx(r))), beta(idx(r)), ci(idx(r), 1), ci(idx(r), 2), ...
            'VariableNames', rows.Properties.VariableNames)]; %#ok<AGROW>
    end
    for a = 1:nR - 1
        for b = a + 1:nR
            H = zeros(1, numel(beta));  H(idx(a)) = 1;  H(idx(b)) = -1;
            [p, F, d1, d2] = coefTest(lmeCell, H);
            est = H * beta;
            lines(end+1, 1) = sprintf('   %s - %s: diff=%.4f, F(%d,%d)=%.2f, p=%s', LABELS{a}, LABELS{b}, ...
                est, d1, d2, F, fmtP(p)); %#ok<SAGROW>
            rows = [rows; table(string(nmP), "difference", string([LABELS{a} ' - ' LABELS{b}]), F, d1, d2, p, est, NaN, NaN, ...
                'VariableNames', rows.Properties.VariableNames)]; %#ok<AGROW>
        end
    end
end
disp(strjoin(lines, newline));
writetable(rows, 'FigS14_stats.csv');
fid = fopen('FigS14_stats.txt', 'w');  fprintf(fid, '%s\n', strjoin(lines, newline));  fclose(fid);

%% ---------------- Figure ----------------
fig = figure('Position', [100 100 1250 480], 'Color', 'w');
try, theme(fig, 'light'); catch, end %#ok<NOCOM>
tl = tiledlayout(fig, 1, 5, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) data and fits
axA = nexttile(tl, 1, [1 3]);  hold(axA, 'on');
xmax = max(T.Log_age);
X0 = log10(10);                              % axis starts at 10 days
xsAll = linspace(X0, xmax, 200)';
subj = T.Subject(1);
hL = gobjects(nR, 1);
for r = 1:nR
    m = T.Region == REGIONS{r};
    scatter(axA, T.Log_age(m), T.R1(m), 28, COLORS(r, :), 'filled', 'MarkerFaceAlpha', 0.5, ...
        'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
end
for r = 1:nR
    nt = table(xsAll, repmat(categorical(string(REGIONS{r}), REGIONS), numel(xsAll), 1), ...
        repmat(subj, numel(xsAll), 1), 'VariableNames', {'Log_age', 'Region', 'Subject'});
    [yf, yci] = predict(lmeFull, nt, 'Conditional', false);
    fill(axA, [xsAll; flipud(xsAll)], [yci(:, 1); flipud(yci(:, 2))], COLORS(r, :), ...
        'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    hL(r) = plot(axA, xsAll, yf, '-', 'Color', COLORS(r, :), 'LineWidth', 3);
end
DPM = 30.4375;                               % days per month
tickMonths = [0.5 1 2 3 6 9 12 15];
set(axA, 'XTick', log10(tickMonths * DPM), 'XTickLabel', string(tickMonths));
xlim(axA, [X0 log10(15.5 * DPM)]);
xlabel(axA, 'Age (months, log scale)');  ylabel(axA, 'R1 (s^{-1})');
title(axA, 'a   R1 from birth to 15 months');
legend(axA, hL, LABELS, 'Location', 'southeast', 'Box', 'off', 'TextColor', 'k');
styleAx(axA);

% (b) intercept, (c) slope
for pnl = 1:2
    ax = nexttile(tl, 3 + pnl);  hold(ax, 'on');
    if pnl == 1, idx = iInt; else, idx = iSlp; end
    hb = gobjects(nR, 1);
    for r = 1:nR
        errorbar(ax, r, beta(idx(r)), beta(idx(r)) - ci(idx(r), 1), ci(idx(r), 2) - beta(idx(r)), ...
            'Color', COLORS(r, :), 'LineStyle', 'none', 'LineWidth', 2, 'CapSize', 12, 'HandleVisibility', 'off');
        hb(r) = scatter(ax, r, beta(idx(r)), 130, COLORS(r, :), 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1);
    end
    xlim(ax, [0.4 nR + 0.6]);
    if pnl == 1, ylim(ax, [0 1]); else, ylim(ax, [0 0.2]); end
    set(ax, 'XTick', 1:nR, 'XTickLabel', LABELS);
    if pnl == 1
        ylabel(ax, 'R1 at birth (s^{-1})');  title(ax, 'b   R1 at birth');
    else
        ylabel(ax, 'Slope (s^{-1} per log_{10} day)');  title(ax, 'c   Rate of change');
    end
    legend(ax, hb, LABELS, 'Location', 'best', 'Box', 'off', 'TextColor', 'k');
    styleAx(ax);
end

set(fig, 'InvertHardcopy', 'off');
base = 'FigS14_R1_birth_and_rate';
exportgraphics(fig, [base '.png'], 'Resolution', 300, 'BackgroundColor', 'w');
exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'w');
try
    print(fig, [base '.svg'], '-dsvg');
catch ME
    warning('SVG export failed (%s). Use the PDF instead.', ME.message);
end
fprintf('\nDone. Outputs written to %s\n', pwd);

function styleAx(ax)
    set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'Box', 'off', 'FontSize', 13, 'LineWidth', 1);
    ax.Title.Color = 'k';  ax.XLabel.Color = 'k';  ax.YLabel.Color = 'k';
    ax.Title.HorizontalAlignment = 'left';
end

function s = fmtP(p)
    if p < 0.0001
        s = '<0.0001';
    else
        s = sprintf('%.4f', p);
    end
end
