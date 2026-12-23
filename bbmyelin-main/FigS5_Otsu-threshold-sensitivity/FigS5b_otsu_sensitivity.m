%% Fig. S5b: sensitivity of MBP coverage to the Otsu threshold (+/-25%)
% Data: Otsu_Threshold_Sensitivity_Results.csv (one row per image x threshold shift;
% 82 images, 13 sample labels from 9 brains, shifts -25% ... +25% in 5% steps).
%
% Main set = all 9 samples (ROIs: 3 per image per sample, 50 x 50 um). Some samples have no true
% MBP staining, so Otsu thresholding of those small ROIs captures background; these samples
% (including the 0-month sample) are retained in all analyses.
%
% Statistics (FigS5b_threshold_agreement.txt/.csv, FigS5b_age_trend.txt):
%  1) Agreement of each shifted-threshold coverage with the Otsu level (0%): image-level
%     Spearman and Pearson (log10) correlations (95% CI), median fold change, and the same
%     correlations on brain means.
%  2) Global agreement across the 11 thresholds: ICC(3,1) of log10 coverage, Kendall's W.
%  3) Age trend per shift: LMM log10(coverage) ~ log(age+1) + (1|Brain); pooled LMM
%     log10(coverage) ~ log(age+1)*Shift + (1|Brain) + (1|Image); the age x Shift term tests
%     whether the age trend depends on the threshold.
% Figure: FigS5b_threshold_agreement.(png|pdf|svg): (left) coverage at -25% and +25% vs the
%     Otsu level with y = x, (right) rank agreement (Spearman rho, 0 = white,
%     0.5 = purple, 1 = near black) between all pairs of thresholds.
%
% Brain ages (months) follow Fig. 1 (Fig1_bc.csv): A15-76 = 0, A15-16 = 1 (0.44 mo),
% 09277024 = 1.5, A19-122 = 4, A22-97 = 5, A20-21 = 6, A14-33 = 24, A22-49 = 108, A22-42 = 300.
clear; close all; clc;
lme_dump([], '', 'FigS5b');   % start a fresh <prefix>_LMM_displays.txt

%% ---------- Load ----------
opts = detectImportOptions('Otsu_Threshold_Sensitivity_Results.csv');
opts = setvartype(opts, {'Filename','Sample_ID'}, 'string');
T = readtable('Otsu_Threshold_Sensitivity_Results.csv', opts);
T = T(~ismissing(T.Filename) & ~isnan(T.Coverage_Percent), :);

brainKey = {'A15-76','A15-16','09277024','A19-122','A22-97','A20-21','A14-33','A22-49','A22-42'};
brainAge = [0, 1, 1.5, 4, 5, 6, 24, 108, 300];
T.Brain = strings(height(T), 1);
T.Age   = nan(height(T), 1);
for k = 1:numel(brainKey)
    m = contains(T.Sample_ID, brainKey{k});
    T.Brain(m) = brainKey{k};
    T.Age(m)   = brainAge(k);
end
assert(~any(isnan(T.Age)), 'Some Sample_IDs could not be assigned to a brain.');
T.Shift  = T.Threshold_Change_Percent;
T.logAge = log(T.Age + 1);
T.logCov = log10(max(T.Coverage_Percent, 1e-4));
T.Brain  = categorical(T.Brain);
T.Image  = categorical(T.Filename);
shifts = unique(T.Shift)';
fprintf('Images: %d | brains: %d | shifts: %d | rows: %d\n', numel(categories(T.Image)), numel(categories(T.Brain)), numel(shifts), height(T));

sets = {'all', true(height(T), 1)};   % all 9 samples, including the 0-month sample
si = 1;                               % set used for the figure
cm = interp1([-25 0 25], [0.20 0.45 0.80; 0.60 0.60 0.60; 0.85 0.30 0.25], shifts);   % blue - grey - red
labs = arrayfun(@(s) sprintf('%+d%%', s), shifts, 'UniformOutput', false);
labs{shifts == 0} = '0% (Otsu)';

%% ---------- Age trend per shift ----------
trend = table();
pooledTxt = '';
for s = 1:size(sets, 1)
    for i = 1:numel(shifts)
        S = T(sets{s,2} & T.Shift == shifts(i), :);
        lme = fitlme(S, 'logCov ~ logAge + (1|Brain)', 'FitMethod', 'REML');
        co = lme.Coefficients; r = strcmp(co.Name, 'logAge');
        trend = [trend; table(string(sets{s,1}), shifts(i), co.Estimate(r), co.SE(r), co.Lower(r), co.Upper(r), co.tStat(r), co.DF(r), co.pValue(r), ...
            'VariableNames', {'Set','Shift','Slope','SE','CI_low','CI_high','tStat','DF','pValue'})]; %#ok<AGROW>
    end
    D = T(sets{s,2}, :);
    lmeI = fitlme(D, 'logCov ~ logAge*Shift + (1|Brain) + (1|Image)', 'FitMethod', 'REML');
    lme_dump(lmeI, ['Pooled LMM, ' char(string(sets{s,1}))], 'FigS5b');
    pooledTxt = [pooledTxt, sprintf('Pooled LMM [%s]: logCov ~ logAge*Shift + (1|Brain) + (1|Image) (N=%d)\n%s\n%s\n', ...
        sets{s,1}, lmeI.NumObservations, evalc('disp(lmeI.Coefficients)'), evalc('disp(anova(lmeI))'))]; %#ok<AGROW>
end
writetable(trend, 'FigS5b_age_trend.csv');
fid = fopen('FigS5b_age_trend.txt', 'w');
fprintf(fid, 'Age trend per threshold shift (log10 coverage ~ log(age+1) + (1|Brain), REML)\n%s\n%s', evalc('disp(trend)'), pooledTxt);
fclose(fid);
type FigS5b_age_trend.txt

%% ---------- Agreement between thresholds ----------
j0 = find(shifts == 0);
agree = table(); glob = table();
for s = 1:size(sets, 1)
    D = T(sets{s,2}, :);
    imgs = string(categories(removecats(D.Image))); nI = numel(imgs);
    nSh = numel(shifts);
    X = nan(nI, nSh); BM = [];
    for i = 1:nSh
        Si = D(D.Shift == shifts(i), :);
        [tf, loc] = ismember(string(Si.Image), imgs); X(loc(tf), i) = Si.Coverage_Percent(tf);
        G = findgroups(Si.Brain); bm = splitapply(@mean, Si.Coverage_Percent, G);
        if isempty(BM), BM = nan(numel(bm), nSh); end
        BM(:, i) = bm; %#ok<SAGROW>
    end
    LX = log10(max(X, 1e-4)); nB = size(BM, 1);
    for i = 1:nSh
        rs = corr(X(:, j0), X(:, i), 'Type', 'Spearman');
        rp = corr(LX(:, j0), LX(:, i));
        ci = tanh(atanh(rp) + [-1.96 1.96] / sqrt(nI - 3));
        bs = corr(BM(:, j0), BM(:, i), 'Type', 'Spearman');
        bp = corr(log10(BM(:, j0)), log10(BM(:, i)));
        agree = [agree; table(string(sets{s,1}), shifts(i), nI, rs, rp, ci(1), ci(2), median(X(:, i) ./ X(:, j0)), nB, bs, bp, ...
            'VariableNames', {'Set','Shift','NImages','ImageSpearman','ImagePearson_log10','ImagePearson_CI_low','ImagePearson_CI_high', ...
            'MedianFoldChange_vs_Otsu','NBrains','BrainSpearman','BrainPearson_log10'})]; %#ok<AGROW>
    end
    % ICC(3,1) (consistency) of log10 coverage over thresholds and Kendall's W
    grand = mean(LX(:)); rm = mean(LX, 2); cmn = mean(LX, 1);
    MSR = nSh * sum((rm - grand).^2) / (nI - 1);
    MSE = sum(sum((LX - rm - cmn + grand).^2)) / ((nI - 1) * (nSh - 1));
    icc = (MSR - MSE) / (MSR + (nSh - 1) * MSE);
    Rk = tiedrank(X); Rj = sum(Rk, 2); Sw = sum((Rj - mean(Rj)).^2);
    W = 12 * Sw / (nSh^2 * (nI^3 - nI));
    glob = [glob; table(string(sets{s,1}), nI, nSh, icc, W, 'VariableNames', {'Set','NImages','NThresholds','ICC31_log10','KendallW'})]; %#ok<AGROW>
end
writetable(agree, 'FigS5b_threshold_agreement.csv');
writetable(glob,  'FigS5b_threshold_agreement_global.csv');
fid = fopen('FigS5b_threshold_agreement.txt', 'w');
fprintf(fid, 'Agreement of shifted-threshold coverage with the Otsu level (0%%)\n%s\n', evalc('disp(agree)'));
fprintf(fid, 'Global agreement across the 11 thresholds (ICC(3,1) of log10 coverage; Kendall W of image ranks)\n%s\n', evalc('disp(glob)'));
fclose(fid);
type FigS5b_threshold_agreement.txt

%% ---------- Figure: agreement ----------
D = T(sets{si,2}, :);
imgs = string(categories(removecats(D.Image))); X = nan(numel(imgs), numel(shifts));
for i = 1:numel(shifts)
    Si = D(D.Shift == shifts(i), :);
    [tf, loc] = ismember(string(Si.Image), imgs); X(loc(tf), i) = Si.Coverage_Percent(tf);
end
fig2 = figure('Color','w','Units','pixels','Position',[100 100 1300 560]);
try, theme(fig2, 'light'); catch, end %#ok<NOCOM>
tl = tiledlayout(fig2, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
axA = nexttile(tl); hold(axA, 'on');
lim = [min(X(:)) max(X(:))] .* [0.7 1.4];
hI = plot(axA, lim, lim, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2);
iM = find(shifts == -25); iP = find(shifts == 25);
hM = scatter(axA, X(:, j0), X(:, iM), 36, cm(iM, :), 'filled', 'MarkerFaceAlpha', 0.65);
hP = scatter(axA, X(:, j0), X(:, iP), 36, cm(iP, :), 'filled', 'MarkerFaceAlpha', 0.65);
set(axA, 'XScale', 'log', 'YScale', 'log', 'Color','w', 'XColor','k', 'YColor','k', 'FontSize', 13, ...
    'Box','off', 'TickDir','out', 'XLim', lim, 'YLim', lim);
xlabel(axA, 'Coverage at Otsu threshold (%)'); ylabel(axA, 'Coverage at shifted threshold (%)');
rM = corr(X(:, j0), X(:, iM), 'Type', 'Spearman'); rP = corr(X(:, j0), X(:, iP), 'Type', 'Spearman');
legend(axA, [hM hP hI], {sprintf('-25%% (Spearman \\rho=%.2f)', rM), sprintf('+25%% (Spearman \\rho=%.2f)', rP), 'y = x'}, ...
    'Location', 'northwest', 'Box', 'off', 'TextColor', 'k');
title(axA, 'Image-level coverage vs Otsu level', 'FontWeight', 'normal', 'Color', 'k');
axB = nexttile(tl);
Rho = corr(X, 'Type', 'Spearman');
imagesc(axB, Rho, [0 1]);
purple = [0.55 0.20 0.75]; nearBlack = [0.08 0.02 0.12];   % 0 = white, 0.5 = purple, 1 = near black
colormap(axB, interp1([0 0.5 1], [1 1 1; purple; nearBlack], linspace(0, 1, 256)'));
cbB = colorbar(axB); cbB.Label.String = 'Spearman \rho (image coverage)'; cbB.Color = 'k'; cbB.Ticks = 0:0.25:1;
set(axB, 'XTick', 1:numel(shifts), 'XTickLabel', labs, 'YTick', 1:numel(shifts), 'YTickLabel', labs, ...
    'FontSize', 11, 'XColor','k', 'YColor','k', 'TickDir','out');
xtickangle(axB, 45); axis(axB, 'square');
xlabel(axB, 'Threshold shift'); ylabel(axB, 'Threshold shift');
title(axB, 'Rank agreement between thresholds', 'FontWeight', 'normal', 'Color', 'k');
b1 = 'FigS5b_threshold_agreement';
exportgraphics(fig2, [b1 '.png'], 'Resolution', 300, 'BackgroundColor', 'white');
exportgraphics(fig2, [b1 '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'white');
try, print(fig2, [b1 '.svg'], '-dsvg'); catch ME, warning('SVG export failed: %s', ME.message); end
