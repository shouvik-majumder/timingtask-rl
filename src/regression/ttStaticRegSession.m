function [S, P] = ttStaticRegSession(B, varargin)
%TTSTATICREGSESSION  Static regressions of lick time on trial history within one session, scored on the last 30 % of its trials.
%
%   [S, P] = ttStaticRegSession(B)
%   [S, P] = ttStaticRegSession(B, 'models', ["yang", "log1", "log2"], 'fitSets', ["first70", "whole"])
%
%   B is one session (as from ttSessionBlocks) with fields tau (lick time, s), R (reward, 0/1), and
%   optionally trialNum and session. Trials without a finite positive lick time are dropped. Design
%   rows are trials 4..n. One set of coefficients is fitted per model and fit set and held fixed for
%   all trials. Reward enters the regressors coded 1 or -1.
%   Fit sets
%     first70   trials 4 to round(0.7 n)
%     whole     trials 4 to n (in sample for the scored trials)
%   Scored trials: max(24, round(0.7 n) + 1) to n.
%   Models
%     yang   lick time (s) = constant + previous lick time and previous lick time x reward at lags 1
%            and 2, least squares (the form of Yang et al., 2025). Predictive density: normal with the
%            residual SD of the fit set.
%     log1   log lick time = constant + previous log lick time and reward at lags 1 and 2, Student-t
%            noise, maximum likelihood (fminsearch from the least-squares fit). Prediction: exp of
%            the fitted value (median).
%     log2   the same location for a log-normal component mixed with an exponential component
%            (weight w, rate r), maximum likelihood (fminsearch from w = 0.1 and w = 0.3). Prediction:
%            median of the mixture.
%   S, one row per model and fit set: session, model, fitSet, nFit, nScored, mae30 (median absolute
%   error of the prediction, s), rLog30 (correlation of the prediction with log lick time), ll30 (mean
%   log predictive density of lick time in s), coef (1 x 5, constant then the regressors in the order
%   above, s or log s per unit of regressor), scale (residual SD for yang, s; t scale or log-normal
%   SD for log1 and log2, log s), nu (log1), wExp and rateExp (log2, rate in 1/s).
%   P, one row per design row, model and fit set: session, trialNum, model, fitSet, lickTime (s),
%   pred (s), logLik (log predictive density of lick time in s), err (log lickTime - log pred),
%   inFit, scored.
p = inputParser; p.addParameter('models', ["yang", "log1", "log2"], @(x) all(ismember(string(x), ["yang", "log1", "log2"]))); p.addParameter('fitSets', ["first70", "whole"], @(x) all(ismember(string(x), ["first70", "whole"])));
p.parse(varargin{:}); o = p.Results;
tau = B.tau(:); ok = isfinite(tau) & tau > 0; tn = (1:numel(tau))'; if isfield(B, 'trialNum') && numel(B.trialNum) == numel(tau), tn = B.trialNum(:); end
y = tau(ok); R = 2 * double(B.R(ok) > 0) - 1; tn = tn(ok); n = numel(y); sess = "session"; if isfield(B, 'session'), sess = string(B.session); end
if n < 30, error('ttStaticRegSession:short', 'session %s has %d trials with a lick', sess, n); end
ly = log(y); idx = (4:n)'; n7 = round(0.7 * n); te = idx >= max(24, n7 + 1); m = numel(idx);
Xy = [ones(m, 1), y(idx - 1), y(idx - 1) .* R(idx - 1), y(idx - 2), y(idx - 2) .* R(idx - 2)]; Xl = [ones(m, 1), ly(idx - 1), R(idx - 1), ly(idx - 2), R(idx - 2)]; ys = y(idx); ls = ly(idx);
os = optimset('Display', 'off', 'MaxFunEvals', 6000, 'MaxIter', 6000, 'TolX', 1e-4, 'TolFun', 1e-4);
f2 = @(q, X, l, yy) log((1 ./ (1 + exp(q(7)))) .* exp(-0.5 * ((l - X * q(1:5)') / exp(q(6))).^2) ./ (sqrt(2 * pi) * exp(q(6)) * yy) + (1 ./ (1 + exp(-q(7)))) .* exp(q(8) - exp(q(8)) * yy) + realmin);
S = {}; P = {};
for fs = string(o.fitSets)
    if fs == "first70", tr = idx <= n7; else, tr = true(m, 1); end
    for md = string(o.models)
        nu = NaN; wE = NaN; rE = NaN;
        switch md
            case "yang"
                b = Xy(tr, :) \ ys(tr); sc = std(ys(tr) - Xy(tr, :) * b); pd = Xy * b; lp = -0.5 * log(2 * pi * sc^2) - 0.5 * ((ys - pd) / sc).^2;
            case "log1"
                b0 = Xl(tr, :) \ ls(tr); s0 = std(ls(tr) - Xl(tr, :) * b0);
                q = fminsearch(@(q) -sum(tlp(ls(tr) - Xl(tr, :) * q(1:5)', exp(q(6)), 2 + exp(q(7)))), [b0', log(0.7 * s0), log(3)], os);
                b = q(1:5)'; sc = exp(q(6)); nu = 2 + exp(q(7)); mu = Xl * b; pd = exp(mu); lp = tlp(ls - mu, sc, nu) - ls;
            case "log2"
                b0 = Xl(tr, :) \ ls(tr); s0 = std(ls(tr) - Xl(tr, :) * b0); best = inf; qb = [];
                for w0 = [0.1 0.3], [q, fv] = fminsearch(@(q) -sum(f2(q, Xl(tr, :), ls(tr), ys(tr))), [b0', log(0.6 * s0), log(w0 / (1 - w0)), log(1 / mean(ys(tr)))], os); if fv < best, best = fv; qb = q; end, end
                b = qb(1:5)'; sc = exp(qb(6)); wE = 1 / (1 + exp(-qb(7))); rE = exp(qb(8)); pd = mixMedian(Xl * b, sc, wE, rE); lp = f2(qb, Xl, ls, ys);
        end
        err = log(ys) - log(max(pd, realmin)); err(pd <= 0) = NaN;
        rl = NaN; if std(pd(te)) > 0, rl = corr(pd(te), ls(te)); end
        S{end+1} = table(sess, md, fs, sum(tr), sum(te), median(abs(ys(te) - pd(te))), rl, mean(lp(te)), b', sc, nu, wE, rE, ...
            'VariableNames', {'session', 'model', 'fitSet', 'nFit', 'nScored', 'mae30', 'rLog30', 'll30', 'coef', 'scale', 'nu', 'wExp', 'rateExp'}); %#ok<AGROW>
        P{end+1} = table(repmat(sess, m, 1), tn(idx), repmat(md, m, 1), repmat(fs, m, 1), ys, pd, lp, err, tr, te, ...
            'VariableNames', {'session', 'trialNum', 'model', 'fitSet', 'lickTime', 'pred', 'logLik', 'err', 'inFit', 'scored'}); %#ok<AGROW>
    end
end
S = vertcat(S{:}); P = vertcat(P{:});
end

function lp = tlp(e, s, nu)
% log density of a Student-t residual with scale s and nu degrees of freedom
lp = gammaln((nu + 1) / 2) - gammaln(nu / 2) - 0.5 * log(nu * pi) - log(s) - (nu + 1) / 2 * log(1 + (e / s).^2 / nu);
end

function m = mixMedian(mu, sd, w, r)
% median of (1 - w) LogNormal(mu, sd) + w Exponential(r), by bisection on log time
lo = -9 * ones(size(mu)); hi = 6 * ones(size(mu));
for it = 1:45
    c = (lo + hi) / 2; F = (1 - w) .* 0.5 .* erfc(-(c - mu) ./ (sd * sqrt(2))) + w .* (1 - exp(-r .* exp(c))); up = F < 0.5; lo(up) = c(up); hi(~up) = c(~up);
end
m = exp((lo + hi) / 2);
end
