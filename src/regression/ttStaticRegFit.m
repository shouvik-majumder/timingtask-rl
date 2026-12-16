function [P, S, info] = ttStaticRegFit(Bs, varargin)
%TTSTATICREGFIT  Static regression of log lick time on trial history and trial covariates, one coefficient vector per session.
%
%   [P, S, info] = ttStaticRegFit(Bs)
%   [P, S, info] = ttStaticRegFit(Bs, 'model', "mix", 'lags', 2, 'covariates', "preCue", 'groups', G)
%   [P, S, info] = ttStaticRegFit(Bs, 'model', "t", 'fitRows', "first70", 'tau', [0.01 0.1 1], 'single', "weak", 'tauSingle', 1)
%
%   Bs is a cell array (as from ttSessionBlocks) or a struct array of sessions with fields tau (lick
%   time, s), R (reward, 0/1), and optionally trialNum, session, sessionIndex, phase, animal, and for
%   a model with covariates cov and covNames. Trials without a finite positive lick time are dropped.
%   Sessions with fewer than 'minTrials' (default 30) remaining trials are skipped.
%
%   Model, trial t of a session, y_t = log lick time (log s), tau_t = lick time (s), r_t = 1 for a
%   reward and -1 otherwise. Design rows are trials max(4, L + 1)..n:
%     x_t  = [1, y_(t-1), r_(t-1), ..., y_(t-L), r_(t-L), z_t]
%     mu_t = x_t' theta, theta constant within the session
%     "mix"  p(tau_t) = (1 - w) LogNormal(tau_t; mu_t, sigma^2) + w Exponential(tau_t; rate)
%     "t"    y_t = mu_t + s e_t, e_t Student t with nu degrees of freedom
%   z_t holds the transformed covariates of trial t (ttCovariateMatrix: durations log s, counts and
%   the lick rate log(1 + x)). Every regressor other than the constant is centred on its mean over
%   the fitting rows of the session and keeps its units, and undefined values are set to 0 after
%   centring. theta(1) is the location at the session means, the history coefficients are in log s
%   per log s (lick time) and log s per unit of r, and the covariate coefficients in log s per log
%   unit of the covariate. No regressor carries the delay of any trial.
%
%   Fit. theta is the maximum a posteriori estimate under theta ~ N(m0, P0), P0 = diag(1, tau^2, ...,
%   tau^2), and the other parameters (sigma, w, rate, or s, nu) are maximum-likelihood estimates, by
%   expectation-maximisation (at most 500 iterations, stop when the objective changes by less than
%   1e-8 per row).
%     "mix"  q_t = posterior probability of the log-normal component. theta = (X' Q X / sigma^2 +
%            P0^-1)^-1 (X' Q y / sigma^2 + P0^-1 m0), sigma^2 = sum(q e^2) / sum(q), w = 1 - mean(q),
%            rate = sum(1 - q) / sum((1 - q) tau). Bounds: sigma >= 0.02, w in [1e-4, 0.95], rate in
%            [0.02, 20] 1/s.
%     "t"    weights u_t = (nu + 1) / (nu + e_t^2 / s^2). The same update of theta with U in place
%            of Q, s^2 = mean(u e^2) (s >= 0.02), and nu maximises the likelihood over [1, 200] every
%            fifth iteration (fminbnd on log nu).
%   Prior of a group of two or more sessions ('groups', default animal and phase): m0 is the
%   maximum-likelihood fit of the same model to the pooled fitting rows of the group, and tau is the
%   value of 'tau' (default [0.003 0.01 0.03 0.1 0.3 1 3]) with the largest sum over the sessions of
%   the Laplace approximation of the log marginal likelihood,
%     l(theta) + log N(theta; m0, P0) + (d / 2) log(2 pi) - 0.5 log det H,
%     H = X' W X / scale^2 + P0^-1, W the weights q or u at convergence.
%   Prior of a group with one session ('single' "weak", default): m0 = (median of y, 0, ..., 0) and
%   tau = 'tauSingle' (default 1), a prior SD of 1 log s per unit for every coefficient. 'single'
%   "pooled" applies the rule of larger groups, which centres the prior on the session's own
%   maximum-likelihood fit.
%   Coefficient SD: square root of the diagonal of H^-1, with the weights and the scale held fixed.
%   'fitRows' "all" (default) fits every design row. "first70" fits the rows before the first scored
%   row of the last 30 % of the trials, and holds theta fixed for the later rows.
%
%   P, one row per design row: session, trialNum, lickTime (s), mu (location, log s), pred (median
%   of the predictive distribution, s), logLik (log density of the lick time in s), err (log lickTime
%   - log pred), qExp (posterior probability of the exponential component, 0 for "t"), pit
%   (predictive CDF at the lick time), inFit.
%   S, one row per session: session, sessionIndex, phase, animal, group, model, priorMode ("pooled" or
%   "weak"), tau, nTrials, nRows, nFitRows, coefNames (1 x d: bias, T<lag>, R<lag>, covariate names
%   without the prefix preCue_), coef, coefSD, coefPrior (m0), coefCentre (constant subtracted from
%   each regressor), scale (sigma or s, log s), nu, wExp, rateExp (1/s), logLik (sum over the design
%   rows), scores on design rows 21..n: ll (mean logLik), mae (median |lickTime - pred|, s), rLog
%   (correlation of log pred with log lick time), and on the last 30 % (trials from max(round(0.7 n) + 1,
%   design row 21)): ll30, mae30, rLog30, nScored30.
%   info, one element per group: group, sessions, tau, evidence (one value per tau), pool (pooled
%   fit: theta, scale, nu, w, rate).
p = inputParser; p.addParameter('model', "mix", @(x) ismember(string(x), ["mix", "t"])); p.addParameter('lags', 2, @(x) isnumeric(x) && x >= 0);
p.addParameter('covariates', "none", @(x) ischar(x) || isstring(x) || iscellstr(x)); p.addParameter('groups', [], @(x) isempty(x) || isstring(x) || iscellstr(x) || iscategorical(x));
p.addParameter('tau', [0.003 0.01 0.03 0.1 0.3 1 3], @isnumeric); p.addParameter('single', "weak", @(x) ismember(string(x), ["weak", "pooled"])); p.addParameter('tauSingle', 1, @isnumeric);
p.addParameter('fitRows', "all", @(x) ismember(string(x), ["all", "first70"])); p.addParameter('minTrials', 30, @isnumeric); p.addParameter('verbose', false, @islogical); p.parse(varargin{:}); o = p.Results;
md = string(o.model); L = o.lags; cov = ttCovariateNames(o.covariates); k = numel(cov); d = 1 + 2 * L + k;
name = "static_" + md; if L ~= 2, name = name + "_L" + L; end, if k > 0, name = name + "_cov"; end
cn = "bias"; for l = 1:L, cn = [cn, "T" + l, "R" + l]; end, cn = [cn, erase(cov, "preCue_")]; %#ok<AGROW>
if isstruct(Bs), Bs = num2cell(Bs); end
nS = numel(Bs); ses = cell(nS, 1); sname = strings(nS, 1); sIdx = nan(nS, 1); ph = strings(nS, 1); an = strings(nS, 1); keep = true(nS, 1);
for s = 1:nS
    B = Bs{s}; tau = B.tau(:); ok = isfinite(tau) & tau > 0; n = numel(tau); tn = (1:n)'; if isfield(B, 'trialNum') && numel(B.trialNum) == n, tn = B.trialNum(:); end
    Z = zeros(n, 0); if k > 0, [~, ~, Z] = ttCovariateMatrix(B, cov); end
    sname(s) = fieldOr(B, 'session', sprintf('session%d', s)); sIdx(s) = fieldOr(B, 'sessionIndex', s); ph(s) = fieldOr(B, 'phase', ""); an(s) = fieldOr(B, 'animal', "");
    if sum(ok) < o.minTrials, keep(s) = false; warning('ttStaticRegFit:short', 'session %s skipped: %d trials with a lick', sname(s), sum(ok)); continue; end
    ses{s} = design(tau(ok), 2 * double(B.R(ok) > 0) - 1, Z(ok, :), tn(ok), L, string(o.fitRows));
end
if isempty(o.groups), grp = an + "|" + ph; else, grp = string(o.groups(:)); end
ses = ses(keep); sname = sname(keep); sIdx = sIdx(keep); ph = ph(keep); an = an(keep); grp = grp(keep); nS = numel(ses);
[gi, gl] = findgroups(grp); P = cell(nS, 1); S = cell(nS, 1); info = struct('group', {}, 'sessions', {}, 'tau', {}, 'evidence', {}, 'pool', {});
for g = 1:numel(gl)
    ks = find(gi == g); [~, ord] = sort(sIdx(ks)); ks = ks(ord); ns = numel(ks);
    if ns == 1 && string(o.single) == "weak"
        q = ses{ks}; m0 = [median(q.y(q.fit)); zeros(d - 1, 1)]; P0 = [1; o.tauSingle^2 * ones(d - 1, 1)];
        fits = {emFit(md, q.X(q.fit, :), q.y(q.fit), q.t(q.fit), m0, diag(1 ./ P0), [])}; tauB = o.tauSingle; ev = NaN; pool = struct('theta', m0, 'scale', NaN, 'nu', NaN, 'w', NaN, 'rate', NaN); pm = "weak";
    else
        Xp = cell(ns, 1); yp = Xp; tp = Xp; for i = 1:ns, q = ses{ks(i)}; Xp{i} = q.X(q.fit, :); yp{i} = q.y(q.fit); tp{i} = q.t(q.fit); end
        pool = emFit(md, vertcat(Xp{:}), vertcat(yp{:}), vertcat(tp{:}), [], [], []); ev = nan(1, numel(o.tau)); best = -inf; fits = {}; tauB = NaN; pm = "pooled";
        for j = 1:numel(o.tau)
            P0 = [1; o.tau(j)^2 * ones(d - 1, 1)]; P0i = diag(1 ./ P0); fj = cell(ns, 1); e = 0;
            for i = 1:ns
                fj{i} = emFit(md, Xp{i}, yp{i}, tp{i}, pool.theta, P0i, pool); dth = fj{i}.theta - pool.theta;
                e = e + fj{i}.llLog - 0.5 * sum(log(P0)) - 0.5 * dth' * P0i * dth - 0.5 * logdet(fj{i}.H);
            end
            ev(j) = e; if e > best, best = e; fits = fj; tauB = o.tau(j); end
        end
        m0 = pool.theta;
    end
    info(end+1) = struct('group', gl(g), 'sessions', sname(ks), 'tau', tauB, 'evidence', ev, 'pool', pool); %#ok<AGROW>
    for i = 1:ns
        s = ks(i); q = ses{s}; f = fits{i}; mu = q.X * f.theta; e = q.y - mu; m = numel(mu);
        if md == "mix"
            a1 = log1p(-f.w) - 0.5 * log(2 * pi) - log(f.scale) - 0.5 * (e / f.scale).^2 - q.y; a2 = log(f.w) + log(f.rate) - f.rate * q.t; mx = max(a1, a2); lp = mx + log(exp(a1 - mx) + exp(a2 - mx));
            qe = exp(a2 - lp); pd = mixMedian(mu, f.scale, f.w, f.rate); pit = (1 - f.w) * 0.5 * erfc(-e / (f.scale * sqrt(2))) + f.w * (1 - exp(-f.rate * q.t));
        else
            lp = tlp(e, f.scale, f.nu) - q.y; qe = zeros(m, 1); pd = exp(mu); pit = tcdf(e / f.scale, f.nu);
        end
        P{s} = table(repmat(sname(s), m, 1), q.tnum, q.t, mu, pd, lp, q.y - log(pd), qe, pit, q.fit, 'VariableNames', {'session', 'trialNum', 'lickTime', 'mu', 'pred', 'logLik', 'err', 'qExp', 'pit', 'inFit'});
        kk = (21:m)'; k3 = (q.first30:m)'; rl = NaN; rl3 = NaN;
        lpd = log(max(pd, realmin)); if numel(kk) > 5 && std(pd(kk)) > 0, rl = corr(lpd(kk), q.y(kk)); end, if numel(k3) > 5 && std(pd(k3)) > 0, rl3 = corr(lpd(k3), q.y(k3)); end
        S{s} = table(sname(s), sIdx(s), ph(s), an(s), grp(s), name, pm, tauB, q.n, m, sum(q.fit), cn, f.theta', sqrt(diag(inv(f.H)))', m0', q.cm, f.scale, f.nu, f.w, f.rate, sum(lp), ...
            mean(lp(kk)), median(abs(q.t(kk) - pd(kk))), rl, mean(lp(k3)), median(abs(q.t(k3) - pd(k3))), rl3, numel(k3), ...
            'VariableNames', {'session', 'sessionIndex', 'phase', 'animal', 'group', 'model', 'priorMode', 'tau', 'nTrials', 'nRows', 'nFitRows', 'coefNames', 'coef', 'coefSD', 'coefPrior', 'coefCentre', 'scale', 'nu', 'wExp', 'rateExp', 'logLik', ...
            'll', 'mae', 'rLog', 'll30', 'mae30', 'rLog30', 'nScored30'});
    end
    if o.verbose, fprintf('ttStaticRegFit %s, group %s: %d sessions, tau %.3g\n', name, gl(g), ns, tauB); end
end
P = vertcat(P{:}); S = vertcat(S{:});
if ~isempty(S), S = sortrows(S, {'animal', 'sessionIndex'}); [~, rk] = ismember(P.session, S.session); [~, so] = sort(rk); P = P(so, :); end
end

function q = design(tau, R, Z, tnum, L, fitRows)
% design rows max(4, L + 1)..n, regressors centred on their mean over the fitting rows
n = numel(tau); y = log(tau); idx = (max(4, L + 1):n)'; raw = zeros(numel(idx), 0);
for l = 1:L, raw = [raw, y(idx - l), R(idx - l)]; end %#ok<AGROW>
raw = [raw, Z(idx, :)]; first30 = max(21, round(0.7 * n) + 1 - idx(1) + 1); fit = true(numel(idx), 1); if fitRows == "first70", fit((1:numel(idx))' >= first30) = false; end
cm = mean(raw(fit, :), 1, 'omitnan'); cm(isnan(cm)) = 0; if isempty(raw), cm = zeros(1, 0); end
X = raw - cm; X(isnan(X)) = 0;
q = struct('X', [ones(numel(idx), 1), X], 'y', y(idx), 't', tau(idx), 'tnum', tnum(idx), 'fit', fit, 'cm', [0, cm], 'n', n, 'first30', first30);
end

function f = emFit(md, X, y, tsec, m0, P0i, init)
% expectation-maximisation with a Gaussian prior N(m0, inv(P0i)) on theta. Empty m0: precision 1e-6 around 0
[n, d] = size(X); if isempty(m0), m0 = zeros(d, 1); P0i = 1e-6 * eye(d); end
if isempty(init)
    th = (X' * X + 1e-6 * eye(d)) \ (X' * y); sc = max(std(y - X * th, 1), 0.05); w = 0.1; rate = 1 / max(mean(tsec), 1e-3); nu = 5;
else
    th = init.theta; sc = init.scale; w = init.w; rate = init.rate; nu = init.nu;
end
prev = -inf; c0 = -0.5 * log(2 * pi);
for it = 0:499
    e = y - X * th; dth = th - m0;
    if md == "mix"
        a1 = log1p(-w) + c0 - log(sc) - 0.5 * (e / sc).^2 - y; a2 = log(w) + log(rate) - rate * tsec; mx = max(a1, a2); l = mx + log(exp(a1 - mx) + exp(a2 - mx)); q = exp(a1 - l);
        obj = sum(l) - 0.5 * dth' * P0i * dth;
        th = (X' * (q .* X) / sc^2 + P0i) \ (X' * (q .* y) / sc^2 + P0i * m0); e = y - X * th; sq = sum(q);
        sc = max(sqrt(sum(q .* e.^2) / max(sq, 1e-9)), 0.02); w = min(max(1 - sq / n, 1e-4), 0.95); r = n - sq;
        if r > 1e-6, rate = min(max(r / max(sum((1 - q) .* tsec), 1e-9), 0.02), 20); end
    else
        u = (nu + 1) ./ (nu + (e / sc).^2); obj = sum(tlp(e, sc, nu)) - 0.5 * dth' * P0i * dth;
        th = (X' * (u .* X) / sc^2 + P0i) \ (X' * (u .* y) / sc^2 + P0i * m0); e = y - X * th; sc = max(sqrt(mean(u .* e.^2)), 0.02);
        if mod(it, 5) == 0, nu = exp(fminbnd(@(ln) -sum(tlp(e, sc, exp(ln))), 0, log(200), optimset('TolX', 1e-3))); end
    end
    if abs(obj - prev) < 1e-8 * max(n, 1), break; end
    prev = obj;
end
e = y - X * th;
if md == "mix"
    a1 = log1p(-w) + c0 - log(sc) - 0.5 * (e / sc).^2 - y; a2 = log(w) + log(rate) - rate * tsec; mx = max(a1, a2); l = mx + log(exp(a1 - mx) + exp(a2 - mx)); q = exp(a1 - l);
    f = struct('theta', th, 'scale', sc, 'nu', Inf, 'w', w, 'rate', rate, 'llLog', sum(l) + sum(y), 'H', X' * (q .* X) / sc^2 + P0i);
else
    u = (nu + 1) ./ (nu + (e / sc).^2);
    f = struct('theta', th, 'scale', sc, 'nu', nu, 'w', 0, 'rate', NaN, 'llLog', sum(tlp(e, sc, nu)), 'H', X' * (u .* X) / sc^2 + P0i);
end
end

function v = logdet(H)
[R, q] = chol(H); if q == 0, v = 2 * sum(log(diag(R))); else, v = log(abs(det(H))); end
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

function v = fieldOr(B, f, dflt)
if isfield(B, f) && ~isempty(B.(f)), v = B.(f); else, v = dflt; end
if ischar(v), v = string(v); end
end
