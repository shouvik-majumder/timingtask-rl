function Z = wrapDist(tau, delay, family, minBlock, nFit)
%WRAPDIST  One lick-time family fitted to the trials of a session and to each delay block, with per-trial component probabilities.
%
%   Z = wrapDist(tau, delay, family, minBlock)
%   Z = wrapDist(tau, delay, family, minBlock, nFit)
%
%   tau, delay: lick times and delays (s) of the fitted trials in trial order. Delay levels are the
%   delays rounded to 0.05 s (as in ttDistCV). When there is more than one level, every level with at
%   least minBlock trials is a delay block and is fitted on its own.
%   With nFit the family is fitted to the first nFit trials alone (upper limit of the response window
%   from these trials), no delay block is fitted, and the per-trial quantities of every trial are
%   evaluated with these parameters (log density not below -700).
%   Early component: the exponential component of 'ln_exp', the log-normal with the smaller median
%   of 'lnmix2' and 'lnmix3'. Other families have no early component (pEarly NaN).
%   Z.pEarly, Z.pEarlyBlock   per trial, posterior probability of the early component under the
%                             session fit and under the fit of the trial's delay block (NaN outside a block)
%   Z.logLik                  per trial, log density under the session fit (log 1/s)
%   Z.pit                     per trial, CDF of the session fit at the lick time
%   Z.blockDelay              per trial, delay level of the block (s, NaN outside a block)
%   Z.units                   one row per fit: unit, delayLevel (s), nTrials, nParam, logLik, llPerTrial,
%                             BIC, predMedian (median of the fitted distribution, s), theta (json),
%                             summary (json, ttDistFamilies summary)
%   Z.params                  one row per fit and quantity: unit, param, value
%   Z.curves                  per fit, table x (s), total, timed, early (densities, 1/s)
fam = ttDistFamilies(family); n = numel(tau); dl = round(delay(:) * 20) / 20; part = nargin > 4 && ~isempty(nFit);
U = {"session", NaN, true(n, 1)}; lv = unique(dl(isfinite(dl)));
if part, U{1, 3} = (1:n)' <= nFit; lv = []; end
if numel(lv) > 1, for d = lv', m = dl == d; if sum(m) >= minBlock, U(end+1, :) = {string(sprintf('delay %.2f s', d)), d, m}; end, end, end %#ok<AGROW>
Z = struct('family', string(family), 'pEarly', nan(n, 1), 'pEarlyBlock', nan(n, 1), 'logLik', nan(n, 1), 'blockDelay', nan(n, 1), 'pit', nan(n, 1));
rows = {}; prm = {}; Z.curves = {};
for u = 1:size(U, 1)
    m = U{u, 3}; x = tau(m); Tm = max(x) * 1.001;
    th = fam.fit(x, Tm); lp = fam.logpdf(x, th, Tm); pe = components(family, th, x);
    if u == 1 && part, Z.pEarly = components(family, th, tau); Z.logLik = max(fam.logpdf(tau(:), th, Tm), -700); Z.pit = arrayfun(@(v) fam.cdf(v, th, Tm), tau(:));
    elseif u == 1, Z.pEarly = pe; Z.logLik = lp; Z.pit = arrayfun(@(v) fam.cdf(v, th, Tm), x(:)); else, Z.pEarlyBlock(m) = pe; Z.blockDelay(m) = U{u, 2}; end
    lo = 1e-3; hi = 60; for i = 1:50, mid = sqrt(lo * hi); if fam.cdf(mid, th, Tm) < 0.5, lo = mid; else, hi = mid; end, end
    sm = fam.summary(th, Tm); md = sqrt(lo * hi);
    rows{end+1} = table(U{u, 1}, U{u, 2}, numel(x), fam.npar, sum(lp), mean(lp), -2 * sum(lp) + fam.npar * log(numel(x)), md, string(jsonencode(th)), string(jsonencode(sm)), ...
        'VariableNames', {'unit', 'delayLevel', 'nTrials', 'nParam', 'logLik', 'llPerTrial', 'BIC', 'predMedian', 'theta', 'summary'}); %#ok<AGROW>
    f = fieldnames(sm); vals = cellfun(@(k) sm.(k), f);
    prm{end+1} = table(repmat(U{u, 1}, numel(f) + 1, 1), [string(f); "predMedian_s"], [vals; md], 'VariableNames', {'unit', 'param', 'value'}); %#ok<AGROW>
    xg = linspace(0.005, prctile(x, 99) * 1.15, 300)'; [~, fT, fE] = components(family, th, xg);
    Z.curves{u} = table(xg, exp(fam.logpdf(xg, th, Tm)), fT, fE, 'VariableNames', {'x', 'total', 'timed', 'early'});
end
Z.units = vertcat(rows{:}); Z.params = vertcat(prm{:});
end

function [pe, fT, fE] = components(family, th, x)
% posterior probability of the early component and the weighted densities of the two parts
x = x(:); ln = @(m, s) exp(-log(x) - log(s) - 0.5 * log(2 * pi) - (log(x) - m).^2 / (2 * s^2));
switch family
    case 'ln_exp'
        w = 1 / (1 + exp(-th(4))); r = exp(th(3)); fT = (1 - w) * ln(th(1), exp(th(2))); fE = w * r * exp(-r * x);
    case {'lnmix2', 'lnmix3'}
        K = 2 + strcmp(family, 'lnmix3'); m = th(1:K); s = exp(th(K+1:2*K)); c = [0, th(2*K+1:3*K-1)]; w = exp(c - max(c)); w = w / sum(w);
        [~, k1] = min(m); fE = w(k1) * ln(m(k1), s(k1)); fT = zeros(size(x)); for k = setdiff(1:K, k1), fT = fT + w(k) * ln(m(k), s(k)); end
    otherwise
        pe = nan(size(x)); fT = nan(size(x)); fE = nan(size(x)); return
end
pe = fE ./ (fT + fE);
end
