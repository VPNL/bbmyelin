%% Fig2de_BCAS1density.m
% Fig. 2D: overall BCAS1+ cell density by layer (all areas pooled)
% Fig. 2E: preOL and newOL density by layer (all areas pooled)
%
% Layers: deep = dark yellow, middle = yellow, superficial = light yellow.
% Age is a continuous variable (months); only 0-6 months are analysed/plotted.
% Linear, exponential and logistic curves (one per layer, slide random
% intercept) are compared by AIC/BIC; only the best one is plotted.
% Needs fitMixedCurve.m, predictMixedCurve.m, compareLayerModels.m (same folder).
%
% Input : Fig2g.csv  (one row per slide x region x ROI x layer x morphology)
% Output: Fig2D_BCAS1_density_by_layer.(png|pdf|svg)
%         Fig2E_preOL_newOL_density_by_layer.(png|pdf|svg)
%         BCAS1_density_by_layer_stats.csv / .txt

clear; clc; close all;
lme_dump([], '', 'Fig2de');   % start a fresh <prefix>_LMM_displays.txt

%% ---------------- Settings ----------------
DATA_FILE      = 'Fig2g.csv';
MORPH_PREOL    = 'stellate';      % assumed = preOL (non-ensheathing BCAS1+ cell)
MORPH_NEWOL    = 'ensheathing';   % assumed = newOL (ensheathing BCAS1+ cell)
MODEL_CRITERION = 'AIC';          % picks the plotted model: 'AIC' or 'BIC'
N_STARTS       = 3;               % starting points for the non-linear fits
AGE_MAX        = 6;               % months: analyse and plot 0-6 months only
USE_LABEL_AGE  = true;            % take age from the slide label (e.g. 5mo_137 -> 5)
LAYERS         = {'deep','middle','superficial'};
LAYER_COLORS   = [0.62 0.43 0.00;   % deep        - dark yellow
                  0.97 0.78 0.05;   % middle      - yellow
                  1.00 0.93 0.55];  % superficial - light yellow
EDGE_COLORS    = [0.45 0.30 0.00; 0.80 0.62 0.00; 0.85 0.75 0.30];

%% ---------------- Load ----------------
opts = detectImportOptions(DATA_FILE);
opts = setvartype(opts, 'Slide_number', 'string');
opts = setvartype(opts, 'SampleID', 'string');
T = readtable(DATA_FILE, opts);
T = T(:, {'Slide_number','BCAS1_density_mm2','Region','SampleID', ...
          'Age_group','Age','Morphology','Layer'});
T.SampleID(ismissing(T.SampleID)) = "NA";
assert(~any(ismissing(T.Slide_number)), 'Missing Slide_number values.');

if USE_LABEL_AGE
    tok = regexp(T.Slide_number, '^([\d\.]+)mo_', 'tokens', 'once');
    for i = 1:height(T)
        if ~isempty(tok{i})
            labAge = str2double(tok{i}{1});
            if labAge ~= T.Age(i)
                T.Age(i) = labAge;
            end
        end
    end
end
T = T(T.Age <= AGE_MAX, :);
T.Slide_ID = categorical(string(T.Age) + "_" + T.Slide_number);
T.Layer    = categorical(string(T.Layer), LAYERS);
T.Region   = categorical(string(T.Region));
T.Morphology = string(T.Morphology);
assert(~any(isundefined(T.Layer)), 'Unexpected Layer labels.');

%% ---------------- Build observation tables ----------------
% One observation = slide x region x ROI x layer.
key = string(T.Slide_ID) + "|" + string(T.Region) + "|" + T.SampleID + "|" + string(T.Layer);
[~, ~, ki] = unique(key);

% overall BCAS1+ density = preOL + newOL
Dall = obsTable(T, ki, true(height(T), 1));
% preOL and newOL
Dpre = obsTable(T, ki, T.Morphology == MORPH_PREOL);
Dnew = obsTable(T, ki, T.Morphology == MORPH_NEWOL);

fprintf('Observations: overall %d, preOL %d, newOL %d (%d slides)\n', ...
    height(Dall), height(Dpre), height(Dnew), numel(unique(Dall.Slide_ID)));

%% ---------------- Statistics ----------------
statsLines = strings(0, 1);
statsRows  = table();
sets  = {Dall, Dpre, Dnew};
names = {'Fig 2D: BCAS1+ density (all cells)', ...
         ['Fig 2E: preOL density (' MORPH_PREOL ')'], ...
         ['Fig 2E: newOL density (' MORPH_NEWOL ')']};
for s = 1:3
    D = sets{s};
    for mode = 1
        f = 'Density ~ Layer * Age + (1|Slide_ID)';
        lab = 'Age continuous (months)';
        lme = fitlme(D, f, 'FitMethod', 'REML');
        lme_dump(lme, [names{s} ' | ' f], 'Fig2de');
        A = anova(lme);
        statsLines(end+1, 1) = sprintf('%s | %s | %s | R2=%.2f', names{s}, lab, f, lme.Rsquared.Ordinary); %#ok<SAGROW>
        for k = 1:height(A)
            statsLines(end+1, 1) = sprintf('   %-18s F(%d,%d)=%.2f, p=%s', ...
                char(A.Term(k)), A.DF1(k), A.DF2(k), A.FStat(k), fmtP(A.pValue(k))); %#ok<SAGROW>
            statsRows = [statsRows; table(string(names{s}), string(lab), string(A.Term(k)), ...
                A.DF1(k), A.DF2(k), A.FStat(k), A.pValue(k), lme.Rsquared.Ordinary, ...
                'VariableNames', {'Measure','AgeCoding','Term','DF1','DF2','F','p','R2'})]; %#ok<AGROW>
        end
    end
end
% Regional check for Fig. 2D (main-text region terms): slide x region means,
% Density ~ Age * Region + (1|Slide_ID). With default dummy coding the 'Age' row is the
% age effect in the reference region (the first region alphabetically).
G = groupsummary(Dall, {'Slide_ID', 'Region'}, 'mean', {'Age', 'Density'});
G.Properties.VariableNames = strrep(G.Properties.VariableNames, 'mean_', '');
fR = 'Density ~ Age * Region + (1|Slide_ID)';
lmeR = fitlme(G, fR, 'FitMethod', 'REML');
lme_dump(lmeR, 'Regional check, Fig 2D', 'Fig2de');
AR = anova(lmeR);
nmR = 'Regional check, Fig 2D: BCAS1+ density with Region (slide x region means)';
statsLines(end+1, 1) = sprintf('%s | Age continuous (months) | %s | R2=%.2f | %d slide x region means', ...
    nmR, fR, lmeR.Rsquared.Ordinary, height(G));
for k = 1:height(AR)
    statsLines(end+1, 1) = sprintf('   %-18s F(%d,%d)=%.2f, p=%s', char(AR.Term(k)), ...
        AR.DF1(k), AR.DF2(k), AR.FStat(k), fmtP(AR.pValue(k))); %#ok<SAGROW>
    statsRows = [statsRows; table(string(nmR), "Age continuous (months)", string(AR.Term(k)), ...
        AR.DF1(k), AR.DF2(k), AR.FStat(k), AR.pValue(k), lmeR.Rsquared.Ordinary, ...
        'VariableNames', {'Measure','AgeCoding','Term','DF1','DF2','F','p','R2'})]; %#ok<AGROW>
end
disp(strjoin(statsLines, newline));
writetable(statsRows, 'BCAS1_density_by_layer_stats.csv');
fid = fopen('BCAS1_density_by_layer_stats.txt', 'w');
fprintf(fid, '%s\n', strjoin(statsLines, newline));
fclose(fid);

%% ---------------- Model comparison (linear / exponential / logistic) ----------------
bestFit = cell(1, 3); bestName = cell(1, 3); cmpTbl = table(); cmpTxt = strings(0, 1);
for s = 1:3
    D = sets{s};
    [bestFit{s}, bestName{s}, tb, tx] = compareLayerModels(D.Age, D.Density, D.Slide_ID, ...
        double(D.Layer), names{s}, LAYERS, MODEL_CRITERION, N_STARTS);
    cmpTbl = [cmpTbl; tb]; %#ok<AGROW>
    cmpTxt(end+1, 1) = string(tx); %#ok<SAGROW>
end
writetable(cmpTbl, 'BCAS1_density_model_comparison.csv');
fid = fopen('BCAS1_density_model_comparison.txt', 'w');
fprintf(fid, '%s\n', strjoin(cmpTxt, newline)); fclose(fid);

%% ---------------- Fig. 2D ----------------
fig = newFigure([100 100 620 520]);
ax = axes(fig); %#ok<LAXES>
plotByLayer(ax, Dall, LAYERS, LAYER_COLORS, EDGE_COLORS, bestFit{1});
title(ax, ['BCAS1+ cell density by layer (best fit: ' bestName{1} ')']);
ylabel(ax, 'BCAS1+ cells / mm^2');
styleAxes(ax);
legend(ax, LAYERS, 'Location', 'northeast', 'Box', 'off', 'TextColor', 'k');
saveFigure(fig, 'Fig2D_BCAS1_density_by_layer');

%% ---------------- Fig. 2E ----------------
fig = newFigure([100 100 1100 480]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax1 = nexttile(tl);
plotByLayer(ax1, Dpre, LAYERS, LAYER_COLORS, EDGE_COLORS, bestFit{2});
title(ax1, ['preOL density (best fit: ' bestName{2} ')']); ylabel(ax1, 'cells / mm^2'); styleAxes(ax1);
ax2 = nexttile(tl);
plotByLayer(ax2, Dnew, LAYERS, LAYER_COLORS, EDGE_COLORS, bestFit{3});
title(ax2, ['newOL density (best fit: ' bestName{3} ')']); styleAxes(ax2);
linkaxes([ax1 ax2], 'y');
legend(ax2, LAYERS, 'Location', 'northwest', 'Box', 'off', 'TextColor', 'k');
saveFigure(fig, 'Fig2E_preOL_newOL_density_by_layer');

fprintf('\nDone. Figures and stats written to %s\n', pwd);

%% =============== local functions ===============
function O = obsTable(T, ki, mask)
    % sum density over the selected morphologies within each observation
    sel = find(mask);
    [u, ~, j] = unique(ki(sel));
    dens = accumarray(j, T.BCAS1_density_mm2(sel), [], @sum);
    first = zeros(numel(u), 1);
    for n = 1:numel(u)
        first(n) = sel(find(j == n, 1));
    end
    O = table(T.Slide_ID(first), T.Region(first), T.Layer(first), T.Age(first), ...
              T.Age_group(first), dens, ...
              'VariableNames', {'Slide_ID','Region','Layer','Age','AgeGroup','Density'});
end

function plotByLayer(ax, D, LAYERS, COLS, ECOLS, best)
    hold(ax, 'on');
    ages = unique(D.Age);
    offs = [-0.07 0 0.07];                     % small dodge (months)
    xs = linspace(0, max(ages), 50)';
    for l = 1:numel(LAYERS)
        m = D.Layer == LAYERS{l};
        scatter(ax, D.Age(m) + offs(l), D.Density(m), 22, COLS(l, :), 'filled', ...
            'MarkerFaceAlpha', 0.6, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
        yf = predictMixedCurve(best, l, xs);        % best-fit curve, no CI (0-6 months)
        plot(ax, xs, yf, '-', 'Color', ECOLS(l, :), 'LineWidth', 3);
    end
    xlabel(ax, 'Age (months)');
    xlim(ax, [-0.4 max(ages) + 0.4]);
    xticks(ax, 0:max(ages));
    hold(ax, 'off');
end

function fig = newFigure(pos)
    fig = figure('Position', pos, 'Color', 'w');
    try, theme(fig, 'light'); catch, end %#ok<NOCOM>
end

function styleAxes(ax)
    set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [0.15 0.15 0.15], ...
        'Box', 'off', 'FontSize', 13, 'LineWidth', 1);
    ax.Title.Color = 'k'; ax.XLabel.Color = 'k'; ax.YLabel.Color = 'k';
end

function saveFigure(fig, base)
    set(fig, 'Color', 'w', 'InvertHardcopy', 'off');
    exportgraphics(fig, [base '.png'], 'Resolution', 300, 'BackgroundColor', 'w');
    exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'w');
    try
        print(fig, [base '.svg'], '-dsvg');
    catch ME
        warning('SVG export failed (%s). Use the PDF instead.', ME.message);
    end
end

function s = fmtP(p)
    if p < 0.0001
        s = '<0.0001';
    else
        s = sprintf('%.4f', p);
    end
end
