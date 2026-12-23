function lme_dump(lme, label, prefix)
%LME_DUMP  Append the full display of a fitted LinearMixedModel to a text file.
%   lme_dump([], '', prefix)     deletes <prefix>_LMM_displays.txt (call once at the top of a script)
%   lme_dump(lme, label, prefix) appends the display (model information, fit statistics,
%                                fixed effects with SE, t, DF, p and 95% CI) and one row per
%                                coefficient to <prefix>_LMM_displays.txt / <prefix>_LMM_coefs.csv
txtFile = [prefix '_LMM_displays.txt'];
csvFile = [prefix '_LMM_coefs.csv'];
if isempty(lme)
    if exist(txtFile, 'file'), delete(txtFile); end
    if exist(csvFile, 'file'), delete(csvFile); end
    return
end
label = char(string(label));
s = regexprep(evalc('disp(lme)'), '</?strong>', '');
fid = fopen(txtFile, 'a');
fprintf(fid, '=== %s ===\n%s\n\n', label, s);
fclose(fid);
C = lme.Coefficients;
mc = lme.ModelCriterion;
n = height(C);
T = table(repmat(string(label), n, 1), repmat(string(char(lme.Formula)), n, 1), ...
    repmat(lme.NumObservations, n, 1), repmat(mc.AIC, n, 1), repmat(mc.BIC, n, 1), ...
    repmat(mc.LogLikelihood, n, 1), repmat(mc.Deviance, n, 1), string(C.Name), C.Estimate, ...
    C.SE, C.tStat, C.DF, C.pValue, C.Lower, C.Upper, ...
    'VariableNames', {'Label', 'Formula', 'N', 'AIC', 'BIC', 'LogLik', 'Deviance', 'Name', ...
    'Estimate', 'SE', 'tStat', 'DF', 'pValue', 'Lower', 'Upper'});
if exist(csvFile, 'file')
    writetable(T, csvFile, 'WriteMode', 'append');
else
    writetable(T, csvFile);
end
end
