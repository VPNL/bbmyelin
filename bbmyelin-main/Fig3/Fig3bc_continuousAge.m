%% Fig. 3b,c -- R1 vs. age (continuous), model comparison, best-fit plots
%
% Fig. 3b: 0-15 months     Fig. 3c: whole age range (0-371 months); both with 95% CI bands
% For each range: linear, exponential and logistic curves (one per region, subject
% random intercept, exact ML) are compared by AIC/BIC; only the best one is plotted.
% The manuscript's mixed model  R1 ~ Region * log(Age_days) + (1|Subject)  is also
% re-run for the ANOVA tables (and a linear-age version for reference).
%
% Needs in the same folder: fitMixedCurve.m, predictMixedCurve.m, compareLayerModels.m
% Input : Fig3bc.csv (Subject, Age_days, Age_group, Region, R1)
% Output: Fig3b_R1_0-15mo_bestFit.(png|pdf|svg), Fig3c_R1_allAges_bestFit.(png|pdf|svg)
%         R1_model_comparison_Fig3bc.(csv|txt), R1_stats_Fig3bc.(csv|txt)

clear; clc; close all;
lme_dump([], '', 'Fig3bc');   % start a fresh <prefix>_LMM_displays.txt

%% ---------------- Settings ----------------
DATA_FILE       = 'Fig3bc.csv';
INFANT_MAX_AGE  = 15;            % months (Age_days < 456.6; identical set to Age_days < 450)
ALL_MAX_AGE     = Inf;           % months; Inf = every participant (0-371 months)
DAYS_PER_MONTH  = 30.4375;
MODEL_CRITERION = 'AIC';         % picks the plotted model: 'AIC' or 'BIC'
N_STARTS        = 3;
REGIONS         = {'V1','CoS','mFus'};
COLORS          = [0.60 0.20 0.80;     % V1   purple
                   0.20 0.80 0.40;     % CoS  green
                   1.00 0.40 0.70];    % mFus pink

%% ---------------- Load ----------------
opts = detectImportOptions(DATA_FILE);
opts = setvartype(opts, 'Region', 'string');
T = readtable(DATA_FILE, opts);
T = T(:, {'Subject','Age_days','Region','R1'});
T = T(~isnan(T.R1) & ~isnan(T.Age_days), :);
T.Age        = T.Age_days / DAYS_PER_MONTH;           % months
T.Log_age    = log(T.Age_days);                       % natural log of days
T.Subject    = categorical(T.Subject);
T.Region     = categorical(string(T.Region), REGIONS);
assert(~any(isundefined(T.Region)), 'Unexpected Region labels.');
T = T(T.Age <= ALL_MAX_AGE, :);

infant = T(T.Age <= INFANT_MAX_AGE, :);
infant.Subject = removecats(infant.Subject);
fprintf('All ages : %d observations, %d participants, %.1f-%.1f months\n', height(T), ...
    numel(categories(removecats(T.Subject))), min(T.Age), max(T.Age));
fprintf('0-%g mo  : %d observations, %d participants\n\n', INFANT_MAX_AGE, height(infant), ...
    numel(categories(infant.Subject)));

ranges(1).label = sprintf('Fig. 3b: 0-%g months', INFANT_MAX_AGE);
ranges(1).short = sprintf('R1, 0-%g months', INFANT_MAX_AGE);
ranges(1).T = infant;  ranges(1).file = 'Fig3b_R1_0-15mo_bestFit';
ranges(1).xlim = [-0.3 INFANT_MAX_AGE + 0.3];  ranges(1).ticks = 0:3:15;
ranges(1).ttl = '0-15 months';  ranges(1).showCI = true;   ranges(1).dodge = 0.08;
ranges(2).label = 'Fig. 3c: whole age range';
ranges(2).short = sprintf('R1, 0-%d months', round(max(T.Age)));
ranges(2).T = T;  ranges(2).file = 'Fig3c_R1_allAges_bestFit';
ranges(2).xlim = [-5 max(T.Age) + 10];  ranges(2).ticks = [0 15 60 120 180 240 300];
ranges(2).ttl = 'whole age range';  ranges(2).showCI = true;  ranges(2).dodge = 1.5;

%% ---------------- Mixed-model ANOVA (manuscript stats) ----------------
lines = strings(0, 1);  rows = table();
for ri = 1:numel(ranges)
    D = ranges(ri).T;
    for mode = 1:2
        if mode == 1
            f = 'R1 ~ Region * Log_age + (1|Subject)';  lab = 'log(Age_days)';
        else
            f = 'R1 ~ Region * Age + (1|Subject)';      lab = 'Age continuous (months)';
        end
        lme = fitlme(D, f, 'FitMethod', 'REML');
        lme_dump(lme, [ranges(ri).label ' | ' lab ' | ' f], 'Fig3bc');
        A = anova(lme);
        lines(end+1, 1) = sprintf('%s | %s | %s | R2=%.2f | %d obs, %d participants', ranges(ri).label, ...
            lab, f, lme.Rsquared.Ordinary, height(D), numel(categories(D.Subject))); %#ok<SAGROW>
        for k = 1:height(A)
            if strcmp(char(A.Term(k)), '(Intercept)'), continue; end
            lines(end+1, 1) = sprintf('   %-22s F(%d,%d)=%.2f, p=%s', char(A.Term(k)), ...
                A.DF1(k), A.DF2(k), A.FStat(k), fmtP(A.pValue(k))); %#ok<SAGROW>
            rows = [rows; table(string(ranges(ri).label), string(lab), string(A.Term(k)), A.DF1(k), ...
                A.DF2(k), A.FStat(k), A.pValue(k), lme.Rsquared.Ordinary, ...
                'VariableNames', {'Range','AgeCoding','Term','DF1','DF2','F','p','R2'})]; %#ok<AGROW>
        end
    end
end
disp(strjoin(lines, newline));
writetable(rows, 'R1_stats_Fig3bc.csv');
fid = fopen('R1_stats_Fig3bc.txt', 'w'); fprintf(fid, '%s\n', strjoin(lines, newline)); fclose(fid);

%% ---------------- Model comparison + plots ----------------
cmpTbl = table();  cmpTxt = strings(0, 1);
for ri = 1:numel(ranges)
    D = ranges(ri).T;
    [best, bestName, tb, tx] = compareLayerModels(D.Age, D.R1, D.Subject, double(D.Region), ...
        ranges(ri).short, REGIONS, MODEL_CRITERION, N_STARTS, 'Region');
    cmpTbl = [cmpTbl; tb]; %#ok<AGROW>
    cmpTxt(end+1, 1) = string(tx); %#ok<SAGROW>

    fig = figure('Position', [100 100 760 560], 'Color', 'w');
    try, theme(fig, 'light'); catch, end %#ok<NOCOM>
    ax = axes(fig); hold(ax, 'on');
    xs = linspace(0, max(D.Age), 300)';
    offs = [-1 0 1] * ranges(ri).dodge;
    for r = 1:numel(REGIONS)
        m = D.Region == REGIONS{r};
        scatter(ax, D.Age(m) + offs(r), D.R1(m), 26, COLORS(r, :), 'filled', ...
            'MarkerFaceAlpha', 0.55, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
    end
    for r = 1:numel(REGIONS)
        [yf, lo, hi] = predictMixedCurve(best, r, xs);
        if ranges(ri).showCI && ~any(isnan(lo))
            fill(ax, [xs; flipud(xs)], [lo; flipud(hi)], COLORS(r, :), 'FaceAlpha', 0.18, ...
                'EdgeColor', 'none', 'HandleVisibility', 'off');
        end
        plot(ax, xs, yf, '-', 'Color', COLORS(r, :), 'LineWidth', 3);
    end
    xlabel(ax, 'Age (months)'); ylabel(ax, 'R1 (s^{-1})');
    title(ax, sprintf('R1, %s: best fit = %s', ranges(ri).ttl, bestName));
    xlim(ax, ranges(ri).xlim); xticks(ax, ranges(ri).ticks);
    legend(ax, REGIONS, 'Location', 'southeast', 'Box', 'off', 'TextColor', 'k');
    set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'Box', 'off', 'FontSize', 13, 'LineWidth', 1);
    ax.Title.Color = 'k'; ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k';
    set(fig, 'InvertHardcopy', 'off');
    exportgraphics(fig, [ranges(ri).file '.png'], 'Resolution', 300, 'BackgroundColor', 'w');
    exportgraphics(fig, [ranges(ri).file '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'w');
    try
        print(fig, [ranges(ri).file '.svg'], '-dsvg');
    catch ME
        warning('SVG export failed (%s). Use the PDF instead.', ME.message);
    end
end
writetable(cmpTbl, 'R1_model_comparison_Fig3bc.csv');
fid = fopen('R1_model_comparison_Fig3bc.txt', 'w'); fprintf(fid, '%s\n', strjoin(cmpTxt, newline)); fclose(fid);
fprintf('\nDone. Outputs written to %s\n', pwd);

function s = fmtP(p)
    if p < 0.0001
        s = '<0.0001';
    else
        s = sprintf('%.4f', p);
    end
end
