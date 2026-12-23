% fitMixedCurve  Fit a linear / exponential / logistic mixed-effects curve by exact ML.
%   R = fitMixedCurve(age, y, slideIdx, grp, nG, modelName, nStarts)
%     age       age in months (vector)
%     y         response (vector)
%     slideIdx  integer slide index per observation (random intercept)
%     grp       integer curve index (1..nG) per observation; separate parameters per curve
%     modelName 'linear' | 'exponential' | 'logistic'
%     nStarts   number of starting points for the non-linear models
%   R has LL, AIC, BIC, k (parameters), theta, se, cov, and the model handle R.M.
%   Same estimator as Fig1bc_continuousAge.m / Fig1d_continuousAge.m (AIC/BIC comparable).

function R = fitMixedCurve(age, y, slideIdx, grp, nG, modelName, nStarts)
    % Exact marginal-ML fit of  y = f_group(age; theta) + u_slide + e  (one curve per group)
    M      = getModel(modelName);
    scale  = max(age);
    ts     = age(:) / scale;
    y      = y(:);  slideIdx = slideIdx(:);  grp = grp(:);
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

    R.M = M;  R.scale = scale;  R.nG = nG;
    R.theta = bestTh;  R.nll = bestF;  R.LL = -bestF;
    R.k = numel(bestTh);  nObs = numel(y);
    R.AIC = 2*R.k + 2*bestF;  R.BIC = R.k*log(nObs) + 2*bestF;

    % Wald covariance from the numerical Hessian (NaN if not positive definite)
    H = numHessian(@(th) negLL(th, M, grp, ts, y, slideIdx, nG), bestTh);
    [~, flag] = chol((H + H')/2);
    if flag == 0
        R.cov = inv((H + H')/2);  R.se = sqrt(diag(R.cov))';
    else
        R.cov = [];  R.se = NaN(size(bestTh));
        warning('Hessian not positive definite for %s; no SE/CI for this fit.', modelName);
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

