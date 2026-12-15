function [P, S] = ttHierPredict(D, fit)
%TTHIERPREDICT  Per-trial predictive distribution and per-session coefficients of a hierarchical fit.
%
%   [P, S] = ttHierPredict(D, fit)
%
%   D is the dataset of the fit and fit the output of ttHierFit or ttHierDyn. Every design row is
%   predicted, fitting rows and held-out rows.
%   Static fit: the predictive distribution of row t of session s uses the posterior of theta_s
%   given the fitting rows: location mu_t = x_t' E theta_s and variance sd_t^2 = sigma_s^2 + x_t'
%   Cov(theta_s) x_t of the log-normal component, with pi_s and lambda_s ("mix"), or a Student t
%   on log lick time with scale sd_t = sqrt(s_s^2 + x_t' Cov(theta_s) x_t) ("t").
%   Dynamic fit: one-step-ahead prediction of the filter, each row before its own update.
%
%   P, one row per design row
%     animal, session, trialNum, lickTime (s), inFit
%     pred       median of the predictive distribution (s). "mix": by bisection on log time.
%     predTimed  exp(mu), median of the log-normal component (s)
%     mu, sd     location and SD of the log-normal component (log s), or location and t scale
%     w, rate    weight and rate (1/s) of the exponential component (0 and NaN for "t")
%     nu         degrees of freedom ("t", Inf otherwise)
%     qExp       posterior probability of the exponential component given the lick (0 for "t")
%     logLik     log predictive density of lick time in s
%     cdf        predictive distribution function at the lick time
%     bias, biasSD   dynamic fit: mean and SD of the intercept before the trial (log s)
%   S: fit.sessions, one row per session with theta and thetaSD (static: posterior mean and SD
%   given the fitting rows. Dynamic: filtered mean and SD after the last fitting row).
o = fit.options; M = hierDesign(D, o, fit.standardisation); st = fit.state; hierCheckRows(M, st); ses = M.ses; y = M.y; N = numel(y); nu = inf(N, 1); bias = nan(N, 1); bsd = nan(N, 1);
if fit.type == "static"
    [mu, v] = hierMoments(M, st.Eth, st.Cth); [sig, w, lam] = hierValues(M, st.par, o.noise); sd = sqrt(sig(ses).^2 + v);
    if o.noise == "mix", w = w(ses); rate = lam(ses); else, nu = w(ses); w = zeros(N, 1); rate = nan(N, 1); end
else
    mu = nan(N, 1); f = nan(N, 1); bk = hierBuckets(M, st.batch);
    for i = 1:numel(bk)
        j = bk(i).ses; [~, ~, pr] = hierFilter(bk(i), st.m0(:, j), st.P0(:, :, j), st.q(j), st.s2(j), st.lpi(j), st.l1pi(j), st.llam(j), "predict"); k = bk(i).row > 0; r = bk(i).row(k);
        mu(r) = pr.mu(k); f(r) = pr.f(k); bias(r) = pr.bias(k); bsd(r) = sqrt(pr.biasVar(k));
    end
    sd = sqrt(f); w = exp(st.lpi(ses))'; rate = exp(st.llam(ses))';
end
if o.noise == "mix"
    z = (y - mu) ./ sd; a1 = log1p(-w) - 0.5 * log(2 * pi) - log(sd) - 0.5 * z.^2 - y; a2 = log(w) + log(rate) - rate .* M.tsec; mx = max(a1, a2); ll = mx + log(exp(a1 - mx) + exp(a2 - mx));
    qe = 1 - exp(a1 - ll); pred = hierMixMedian(mu, sd, w, rate); cdf = (1 - w) .* 0.5 .* erfc(-z / sqrt(2)) + w .* (-expm1(-rate .* M.tsec));
else
    ll = hierLogPdf(y, [], mu, 0, sd, nu, [], "t") - y; qe = zeros(N, 1); pred = exp(mu); cdf = tcdf((y - mu) ./ sd, nu);
end
P = table(M.sessions.animal(ses), M.sessions.session(ses), M.trialNum, M.tsec, M.fit, pred, exp(mu), mu, sd, w, rate, nu, qe, ll, cdf, ...
    'VariableNames', {'animal', 'session', 'trialNum', 'lickTime', 'inFit', 'pred', 'predTimed', 'mu', 'sd', 'w', 'rate', 'nu', 'qExp', 'logLik', 'cdf'});
if fit.type == "dynamic", P.bias = bias; P.biasSD = bsd; end
S = fit.sessions;
end
