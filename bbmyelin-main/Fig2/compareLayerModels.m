% compareLayerModels  Compare linear, exponential and logistic curves (one curve per layer)
%   [best, bestName, tbl, txt] = compareLayerModels(age, y, slideID, layerIdx, label, layers, criterion, nStarts)
%     age, y     vectors; slideID: categorical/string slide ID (random intercept)
%     layerIdx   integer layer index 1..numel(layers)
%     criterion  'AIC' or 'BIC' (picks the model that is plotted)
%     groupName  optional label for the grouping (default 'Layer'; e.g. 'Region')
%   Also reports a likelihood-ratio test of group-specific curves vs. one shared curve.
function [best, bestName, tbl, txt] = compareLayerModels(age, y, slideID, layerIdx, label, layers, criterion, nStarts, groupName)
    if nargin < 9, groupName = 'Layer'; end      % name of the grouping used in the text output
    names = {'linear', 'exponential', 'logistic'};
    slideIdx = grp2idx(slideID);
    nL = numel(layers);
    fits = cell(1, 3);
    fprintf('\n=== %s: model comparison (%d observations, %d slides) ===\n', label, numel(y), max(slideIdx));
    for mi = 1:3
        fprintf('Fitting %-12s ... ', names{mi});
        fits{mi} = fitMixedCurve(age, y, slideIdx, layerIdx, nL, names{mi}, nStarts);
        fprintf('logLik=%9.2f  AIC=%9.2f  BIC=%9.2f  (%d parameters)\n', ...
            fits{mi}.LL, fits{mi}.AIC, fits{mi}.BIC, fits{mi}.k);
    end
    LL = cellfun(@(f) f.LL, fits);   AIC = cellfun(@(f) f.AIC, fits);
    BIC = cellfun(@(f) f.BIC, fits); K = cellfun(@(f) f.k, fits);
    if strcmp(criterion, 'BIC'), crit = BIC; else, crit = AIC; end
    [~, ib] = min(crit);
    dAIC = AIC - min(AIC);  w = exp(-dAIC/2);  w = w/sum(w);
    bestTxt = repmat({''}, 3, 1);
    for mi = 1:3
        if AIC(mi) == min(AIC) && BIC(mi) == min(BIC), bestTxt{mi} = 'Lowest AIC/BIC';
        elseif AIC(mi) == min(AIC),                    bestTxt{mi} = 'Lowest AIC';
        elseif BIC(mi) == min(BIC),                    bestTxt{mi} = 'Lowest BIC';
        end
    end
    tbl = table(repmat({label}, 3, 1), names(:), K(:), AIC(:), BIC(:), LL(:), dAIC(:), w(:), bestTxt, ...
        'VariableNames', {'Measure','Model','nParameters','AIC','BIC','LogLikelihood','dAIC','AkaikeWeight','BestFit'});
    disp(tbl(:, 2:end));

    best = fits{ib};  bestName = names{ib};
    shared = fitMixedCurve(age, y, slideIdx, ones(size(y)), 1, bestName, nStarts);
    chi = max(2*(best.LL - shared.LL), 0);  df = best.k - shared.k;
    p = 1 - chi2cdf(chi, df);
    if p < 0.0001, ps = '<0.0001'; else, ps = sprintf('%.4f', p); end
    lrt = sprintf('%s-specific vs. one shared %s curve: LRT chi2(%d)=%.2f, p=%s', groupName, bestName, df, chi, ps);

    txt = sprintf('%s\n', label);
    for mi = 1:3
        txt = [txt, sprintf('  %-12s k=%d, logLik=%.2f, AIC=%.2f, BIC=%.2f, dAIC=%.2f  %s\n', ...
            names{mi}, K(mi), LL(mi), AIC(mi), BIC(mi), dAIC(mi), bestTxt{mi})]; %#ok<AGROW>
    end
    txt = [txt, sprintf('Best model (%s): %s\n%s\n', criterion, bestName, lrt)];
    mult = best.M.mult(best.scale);
    for l = 1:nL
        ii = (l-1)*best.M.n + (1:best.M.n);
        for j = 1:best.M.n
            txt = [txt, sprintf('  %s: %s = %.4g (SE %.3g)\n', layers{l}, best.M.names{j}, ...
                best.theta(ii(j))*mult(j), best.se(ii(j))*mult(j))]; %#ok<AGROW>
        end
    end
    fprintf('%s', txt);
end
