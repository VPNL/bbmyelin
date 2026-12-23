% predictMixedCurve  Population (fixed-effect) curve g with 95% Wald CI (delta method).
%   [yhat, lo, hi] = predictMixedCurve(R, g, ages)
function [yhat, lo, hi] = predictMixedCurve(R, g, ages)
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

