function [P, S, settings] = ttRegFitSessions(Bs, varargin)
%TTREGFITSESSIONS  Dynamic regression of lick time on trial history and trial covariates, filtered causally through every session.
%
%   [P, S, settings] = ttRegFitSessions(Bs)
%   [P, S, settings] = ttRegFitSessions(Bs, 'model', "TR2_log_t", 'settings', "self", 'selfTrials', "first70")
%   [P, S, settings] = ttRegFitSessions(Bs, 'model', ttRegModel("TR2_mix", 'which', "none"), 'groups', G)
%   [P, S, settings] = ttRegFitSessions(Bs, 'model', ttRegModel("TR2_mix", 'covariates', "preCue"), 'settings', "pooled")
%   [P, S, settings] = ttRegFitSessions(Bs, 'settings', "crossfold", 'fitTrials', "first70")
%   [P, S] = ttRegFitSessions(Bs, 'useSettings', settings(1))
%
%   Bs is a cell array (as from ttSessionBlocks) or a struct array of sessions with fields tau (lick
%   time, s), R (reward, 0/1), and optionally delay (s), trialNum, session, sessionIndex, phase,
%   animal, and for a model with covariates cov (raw covariate values, one column per covariate) and
%   covNames (ttSessionBlocks). Trials without a finite positive lick time are dropped. Sessions with
%   fewer than 'minTrials' (default 30) remaining trials are skipped.
%
%   Model (ttRegModel, default "TR2_mix"): y_t = x_t' b_t + noise with y the log lick time (or the
%   lick time in s), x_t = [bias; regressors of trial history at lags 1..L], regressors centred and
%   scaled, so that the bias is the prediction at average history. The coefficients selected by
%   'which' follow random walks with step variance v * s2. Every trial is predicted from the earlier
%   trials of its own session only (filter prediction, ttKalman, ttKalmanT, ttKalmanMix). Design rows
%   are trials max(4, L + 1)..n of a session.
%   "TR2_mix": log lick time and reward at lags 1 and 2, the bias follows a random walk, the history
%   coefficients are constant, and the lick is drawn from a log-normal component with median
%   exp(x_t' b_t) with probability 1 - w and from an exponential component with rate r otherwise.
%   "TR2_log_t": the same regressors with Student-t noise on log lick time.
%   Covariates (ttRegModel 'covariates'): the transformed covariates of trial t (ttCovariateMatrix)
%   are appended to x_t. Their coefficients are constant within the session, start at the
%   least-squares estimate of the pooled fitting trials and share the prior variance of the history
%   coefficients. With 'scaling' "session" (the default with covariates) every regressor other than
%   the bias is centred on its mean over the design rows of the session and keeps its units, and
%   undefined values are set to 0 after centring. The centring constants of a session are computed
%   from all its design rows, so a prediction uses the earlier trials, the settings and these
%   constants. With 'fitTrials' "first70" (or 'selfTrials' "first70") they are computed from the
%   design rows of the fitting trials of the session. No regressor carries the delay of any trial.
%
%   Settings: regressor centring and scaling (mu, sd), starting coefficients b0 (least squares on the
%   pooled fitting trials, for the two-component model then weighted least squares with the posterior
%   probability of the log-normal component), prior variances p0 (one for the bias and one for the
%   history coefficients in the two-component model, one for all coefficients otherwise), step
%   variances v, noise variance s2 (and degrees of freedom nu for "t"), exponential weight and rate
%   (eta, rate, and nW, nR for mix "online"). They maximise the sum over the fitting sessions of the
%   log one-step-ahead predictive density (the marginal likelihood of the filter), by fminsearch from
%   two starts (step variances 1e-2 and 1e-4 relative to s2). Two-component model: penalty
%   0.5 (log p0b / 3)^2 + 0.5 sum ((log v - log 1e-3) / 3)^2 + 0.5 sum (eta(2:end) / 3)^2, the
%   settings are refitted after the weighted least-squares b0, and mix "online" and "hist" start at
%   the "const" optimum. One-component models: no penalty, s2 profiled out for "gauss".
%   'settings'
%     "crossfold"  per group (animal and phase by default), sessions in sessionIndex order are split
%                  into two folds by alternating order. Settings fitted on one fold are applied to
%                  the sessions of the other. Needs at least 2 sessions per group.
%     "self"       per session, settings fitted on the session itself. Predictions remain causal
%                  given the settings. 'selfTrials' "first70" fits the settings on the trials before
%                  the first scored trial of the last 30 % only, so that ll30, mae30 and rLog30 are
%                  held out. "all" (default) fits on the whole session.
%     "auto"       (default) "crossfold" for groups with 2 or more sessions, "self" otherwise.
%     "pooled"     per group, settings fitted on all sessions of the group and applied to the same
%                  sessions.
%   'fitTrials'    "all" (default) or "first70". With "first70", in every mode, the sessions that
%                  supply the settings enter the fit with their fitting trials only: the first
%                  max(23, round(0.7 n)) of the n trials with a lick, which are the trials before the
%                  first scored trial of the last 30 %. The filter then runs through all trials of
%                  every session, so that ll30, mae30 and rLog30 score trials that entered no fit.
%   'groups'       one label per session for "crossfold". Default: animal and phase fields.
%   'useSettings'  one element of a settings output, applied to every session without fitting.
%
%   P, one row per design row: session, trialNum, lickTime (s), pred (median of the predictive
%   distribution, s), predMean (its mean, s), predVar (variance of the prediction of the log-normal or
%   single component on the fitting scale), predTimed (exp(x' b) on the log scale, s), w and rate
%   (exponential weight and rate before the trial, 1/s, 0 and NaN for one-component models), qExp
%   (posterior probability of the exponential component given the lick), logLik (log predictive
%   density of the lick time in s), err (log lickTime - log pred), bias (bias term before the trial,
%   log s or s), biasPost (after the trial), biasStep (biasPost - bias), longBlock (trial in the
%   long-delay block of a two-delay session), coef (n x d coefficients before the trial in design
%   order, fitting-scale units per SD of the regressor, or per unit with 'scaling' "session"),
%   biasSD (posterior SD of the bias term before the trial given the settings), biasSmooth and
%   biasSmoothSD (bias term given all trials of the session and its SD, ttKalmanSmooth), pit
%   (predictive CDF at the observed lick time).
%   Design order: bias, then for each lag the regressors in the order T, R, I, then drive regressors,
%   then covariates.
%   Block "bias": bias short, bias long, history. Block "all": bias short, history short, bias long,
%   history long.
%   S, one row per session: session, sessionIndex, phase, animal, group, model, settingsMode,
%   fitIndex (element of settings), nTrials, nRows, scores on design rows 21..n: ll (mean logLik),
%   mae and meanAbs (median and mean |lickTime - pred|, s), r (correlation of pred with lick time),
%   rLog (correlation of log pred with log lick time), madExplained (1 - mae / median |lickTime - mean|), madExplainedMed (the
%   same around the median), r2 (1 - sum (lickTime - predMean)^2 / sum (lickTime - mean)^2), nScored,
%   and on the last 30 % (trials from max(round(0.7 n) + 1, design row 21), n trials with a lick):
%   ll30, mae30, rLog30 (the same definitions on those trials), nScored30. Also maeTimed (median |lickTime - predTimed|), meanW, meanQexp,
%   rComp (correlation of w with qExp), wEnd, rateEnd, startGap (difference of the objective between
%   the two starts), the settings p0Bias, p0Hist, vBias, s2, nu, wExp (exponential weight at the
%   start of the session, or at average history in the short block for mix "hist"), rateExp, nW, nR,
%   and settingsJson. Coefficients of the session: coefNames (1 x d: bias, T<lag>, R<lag>, I<lag>,
%   drive names, covariate names without the prefix preCue_), coef (1 x d, filtered coefficients
%   after the last trial), coefSD (1 x d, their posterior SD given the settings, sqrt(s2 diag(P))),
%   coefCentre (1 x d, the constant subtracted from each regressor, 0 for the bias), coefScale
%   (1 x d, the divisor of each regressor, 1 with 'scaling' "session") and biasSmoothMean (session
%   mean of the smoothed bias).
%   settings, one element per fit: model, mode, group, fitSessions, applySessions, nFitRows, p0, v,
%   s2, nu, eta, rate, nW, nR, gap, objective, info (mu, sd, b0, biasCols).
p = inputParser; p.addParameter('model', "TR2_mix", @(x) isstruct(x) || isstring(x) || ischar(x)); p.addParameter('settings', "auto", @(x) ismember(string(x), ["auto", "self", "crossfold", "pooled"]));
p.addParameter('groups', [], @(x) isempty(x) || isstring(x) || iscellstr(x) || iscategorical(x)); p.addParameter('selfTrials', "all", @(x) ismember(string(x), ["all", "first70"]));
p.addParameter('useSettings', [], @(x) isempty(x) || (isstruct(x) && isscalar(x))); p.addParameter('verbose', false, @islogical); p.addParameter('minTrials', 30, @isnumeric);
p.addParameter('fitTrials', "all", @(x) ismember(string(x), ["all", "first70"])); p.parse(varargin{:}); o = p.Results; trAll = string(o.fitTrials) == "first70";
sp = o.model; if ~isstruct(sp), sp = ttRegModel(sp); end
if ~isfield(sp, 'cov'), sp.cov = strings(1, 0); sp.scaling = "pooled"; end
if isstruct(Bs), Bs = num2cell(Bs); end
nS = numel(Bs); ses = cell(nS, 1); name = strings(nS, 1); sIdx = nan(nS, 1); ph = strings(nS, 1); an = strings(nS, 1); keep = true(nS, 1);
for s = 1:nS
    B = Bs{s}; tau = B.tau(:); ok = isfinite(tau) & tau > 0; n = numel(tau);
    dl = nan(n, 1); if isfield(B, 'delay') && numel(B.delay) == n, dl = B.delay(:); end
    tn = (1:n)'; if isfield(B, 'trialNum') && numel(B.trialNum) == n, tn = B.trialNum(:); end
    Z = zeros(n, 0); if ~isempty(sp.cov), [~, ~, Z] = ttCovariateMatrix(B, sp.cov); end
    ses{s} = struct('y', tau(ok), 'R', 2 * double(B.R(ok) > 0) - 1, 'dl', dl(ok), 'tnum', tn(ok), 'Z', Z(ok, :));
    name(s) = fieldOr(B, 'session', sprintf('session%d', s)); sIdx(s) = fieldOr(B, 'sessionIndex', s); ph(s) = fieldOr(B, 'phase', ""); an(s) = fieldOr(B, 'animal', "");
    if sum(ok) < o.minTrials, keep(s) = false; warning('ttRegFitSessions:short', 'session %s skipped: %d trials with a lick', name(s), sum(ok)); end
end
if isempty(o.groups), grp = an + "|" + ph; else, grp = string(o.groups(:)); end
ses = ses(keep); name = name(keep); sIdx = sIdx(keep); ph = ph(keep); an = an(keep); grp = grp(keep); nS = numel(ses);
% jobs: settings fitted on train sessions, applied to test sessions
jobs = {};
if ~isempty(o.useSettings)
    jobs{1} = struct('train', [], 'test', (1:nS)', 'mode', "given", 'group', "", 'truncate', trAll);
else
    [gi, gl] = findgroups(grp);
    for i = 1:numel(gl)
        k = find(gi == i); [~, ord] = sort(sIdx(k)); k = k(ord); ns = numel(k); md = string(o.settings);
        if md == "auto", if ns >= 2, md = "crossfold"; else, md = "self"; end, end
        if md == "crossfold"
            if ns < 2, error('ttRegFitSessions:crossfold', 'group %s has %d session, crossfold needs 2 or more', gl(i), ns); end
            fold = 1 + mod((1:ns)', 2);
            for f = 1:2, jobs{end+1} = struct('train', k(fold ~= f), 'test', k(fold == f), 'mode', md, 'group', gl(i), 'truncate', trAll); end %#ok<AGROW>
        elseif md == "pooled"
            jobs{end+1} = struct('train', k, 'test', k, 'mode', md, 'group', gl(i), 'truncate', trAll); %#ok<AGROW>
        else
            for s = k', jobs{end+1} = struct('train', s, 'test', s, 'mode', md, 'group', gl(i), 'truncate', trAll || string(o.selfTrials) == "first70"); end %#ok<AGROW>
        end
    end
end
nJ = numel(jobs); res = cell(nJ, 1); given = o.useSettings; M = 0;
try, pool = gcp('nocreate'); if ~isempty(pool), M = pool.NumWorkers; end, catch, end
if o.verbose, fprintf('ttRegFitSessions %s: %d sessions, %d fits\n', sp.name, nS, nJ); end
parfor (j = 1:nJ, M)
    res{j} = runJob(jobs{j}, ses, sp, given);
end
P = {}; S = {}; settings = [];
for j = 1:nJ
    h = res{j}.h; h.model = sp.name; h.applySessions = name(jobs{j}.test);
    if jobs{j}.mode ~= "given" || ~isfield(h, 'fitSessions'), h.mode = jobs{j}.mode; h.group = jobs{j}.group; h.fitSessions = name(jobs{j}.train); end
    h = orderfields(h, {'model', 'mode', 'group', 'fitSessions', 'applySessions', 'nFitRows', 'p0', 'v', 's2', 'nu', 'eta', 'rate', 'nW', 'nR', 'gap', 'objective', 'info'});
    settings = [settings; h]; %#ok<AGROW>
    for i = 1:numel(jobs{j}.test)
        s = jobs{j}.test(i); tr = res{j}.trials{i}; tr = [table(repmat(name(s), height(tr), 1), 'VariableNames', {'session'}), tr]; P{end+1} = tr; %#ok<AGROW>
        r = res{j}.rows{i}; info = h.info; bc = info.biasCols(1); d = numel(info.b0); hc = setdiff(1:d, info.biasCols);
        p0h = NaN; if ~isempty(hc), p0h = h.p0(hc(1)); end
        wE = NaN; if ~isempty(h.eta), wE = min(max(1 / (1 + exp(-h.eta(1))), 1e-4), 0.95); end
        js = string(jsonencode(struct('p0', h.p0(:)', 'v', h.v(:)', 's2', h.s2, 'nu', h.nu, 'eta', h.eta(:)', 'rate', h.rate, 'nW', h.nW, 'nR', h.nR, 'b0', info.b0(:)', 'mu', info.mu, 'sd', info.sd)));
        lab = table(name(s), sIdx(s), ph(s), an(s), grp(s), sp.name, h.mode, j, 'VariableNames', {'session', 'sessionIndex', 'phase', 'animal', 'group', 'model', 'settingsMode', 'fitIndex'});
        st = table(h.gap, h.p0(bc), p0h, h.v(bc), h.s2, h.nu, wE, h.rate, h.nW, h.nR, js, 'VariableNames', {'startGap', 'p0Bias', 'p0Hist', 'vBias', 's2', 'nu', 'wExp', 'rateExp', 'nW', 'nR', 'settingsJson'});
        S{end+1} = [lab, r, st]; %#ok<AGROW>
    end
end
P = vertcat(P{:}); S = vertcat(S{:});
S = sortrows(S, {'animal', 'sessionIndex'}); [~, rk] = ismember(P.session, S.session); [~, so] = sort(rk); P = P(so, :);
if o.verbose, fprintf('ttRegFitSessions %s done: median ll30 %.4f\n', sp.name, median(S.ll30, 'omitnan')); end
end

function out = runJob(J, ses, sp, given)
if J.mode == "given"
    h = given;
else
    y = cell(numel(J.train), 1); R = y; dl = y; Z = y;
    for i = 1:numel(J.train)
        q = ses{J.train(i)}; n = numel(q.y); m = n;
        if J.truncate, m = max(24, round(0.7 * n) + 1) - 1; end
        y{i} = q.y(1:m); R{i} = q.R(1:m); dl{i} = q.dl(1:m); Z{i} = q.Z(1:m, :);
    end
    if sp.noise == "mix", h = fitMix(y, R, dl, Z, sp); else, h = fitOne(y, R, dl, Z, sp); end
end
out = struct('h', h, 'trials', {cell(numel(J.test), 1)}, 'rows', {cell(numel(J.test), 1)});
for i = 1:numel(J.test)
    [out.trials{i}, out.rows{i}] = applySettings(h, sp, ses{J.test(i)}, J.truncate);
end
end

function [tr, row] = applySettings(h, sp, q, trunc)
% trunc: the centring constants of 'scaling' "session" come from the fitting trials of the session
nc = []; if trunc, nc = max(24, round(0.7 * numel(q.y)) + 1) - 1; end
[X, yy, ~, idx, z, cm, cs] = regDesign(q.y, q.R, q.dl, q.Z, sp, h.info, nc); ys = q.y(idx); n = numel(yy); isLog = sp.scale == "log";
switch sp.noise
    case "mix"
        Zw = zmat(X, z, sp.mix); w0 = 1 ./ (1 + exp(-Zw * h.eta(:))); w0 = min(max(w0, 1e-4), 0.95);
        K = ttKalmanMix(yy, X, h.v, h.info.b0, h.p0, h.s2, w0, h.rate, ys, h.nW, h.nR, true); pv = h.s2 * K.f; lp = K.lp - yy;
        pt = exp(K.pred); pmn = (1 - K.w) .* exp(K.pred + pv / 2) + K.w ./ K.rate; pd = mixMedian(K.pred, sqrt(pv), K.w, K.rate); qe = 1 - K.q; w = K.w; rt = K.rate;
        pit = (1 - K.w) .* 0.5 .* erfc(-K.e ./ sqrt(2 * pv)) + K.w .* (1 - exp(-K.rate .* ys));
    case "gauss"
        K = ttKalman(yy, X, h.v, h.info.b0, h.p0, true); pv = h.s2 * K.f; lp = -0.5 * (log(2 * pi * pv) + K.e.^2 ./ pv); pit = 0.5 * erfc(-K.e ./ sqrt(2 * pv));
    otherwise
        K = ttKalmanT(yy, X, h.v, h.info.b0, h.p0, h.s2, h.nu, true); lp = K.lp; pv = h.s2 * K.f; u = K.e ./ sqrt(pv);
        if h.nu == 0, pit = 0.5 * exp(-sqrt(2) * abs(u)); pit(u > 0) = 1 - pit(u > 0); else, pit = tcdf(u, h.nu); end
end
if sp.noise ~= "mix"
    if isLog, pd = exp(K.pred); pmn = exp(K.pred + pv / 2); lp = lp - log(ys); else, pd = K.pred; pmn = K.pred; end
    pt = pd; w = zeros(n, 1); rt = nan(n, 1); qe = zeros(n, 1);
end
bc = h.info.biasCols; bias = sum(X(:, bc) .* K.bPred(:, bc), 2); bpost = sum(X(:, bc) .* K.bFilt(:, bc), 2);
[bS, PS] = ttKalmanSmooth(K); bsm = sum(X(:, bc) .* bS(:, bc), 2); sdp = nan(n, 1); sds = nan(n, 1);
for t = 1:n, xb = X(t, bc)'; sdp(t) = sqrt(h.s2 * (xb' * K.PPred(bc, bc, t) * xb)); sds(t) = sqrt(h.s2 * max(xb' * PS(bc, bc, t) * xb, 0)); end
err = log(ys) - log(max(pd, realmin)); err(pd <= 0) = NaN;
tr = table(q.tnum(idx), ys, pd, pmn, pv, pt, w, rt, qe, lp, err, bias, bpost, bpost - bias, z, K.bPred, sdp, bsm, sds, pit, ...
    'VariableNames', {'trialNum', 'lickTime', 'pred', 'predMean', 'predVar', 'predTimed', 'w', 'rate', 'qExp', 'logLik', 'err', 'bias', 'biasPost', 'biasStep', 'longBlock', 'coef', 'biasSD', 'biasSmooth', 'biasSmoothSD', 'pit'});
k = (21:n)'; k3 = (max(21, round(0.7 * numel(q.y)) + 1 - idx(1) + 1):n)';
e = ys(k) - pd(k); e0 = ys(k) - mean(ys(k)); r = NaN; rl = NaN; lpd = log(max(pd, realmin)); if numel(k) > 5 && std(pd(k)) > 0, r = corr(pd(k), ys(k)); rl = corr(lpd(k), log(ys(k))); end
rl3 = NaN; if numel(k3) > 5 && std(pd(k3)) > 0, rl3 = corr(lpd(k3), log(ys(k3))); end
rc = NaN; if numel(k) > 5 && std(w(k)) > 1e-9, rc = corr(w(k), qe(k)); end
row = table(numel(q.y), n, mean(lp(k)), median(abs(e)), mean(abs(e)), r, rl, 1 - median(abs(e)) / median(abs(e0)), 1 - median(abs(e)) / median(abs(ys(k) - median(ys(k)))), ...
    1 - sum((ys(k) - pmn(k)).^2) / sum(e0.^2), numel(k), mean(lp(k3)), median(abs(ys(k3) - pd(k3))), rl3, numel(k3), median(abs(ys(k) - pt(k))), mean(w(k)), mean(qe(k)), rc, w(end), rt(end), ...
    'VariableNames', {'nTrials', 'nRows', 'll', 'mae', 'meanAbs', 'r', 'rLog', 'madExplained', 'madExplainedMed', 'r2', 'nScored', 'll30', 'mae30', 'rLog30', 'nScored30', 'maeTimed', 'meanW', 'meanQexp', 'rComp', 'wEnd', 'rateEnd'});
row.coefNames = coefNames(sp); row.coef = K.bFilt(end, :); row.coefSD = sqrt(h.s2 * max(diag(K.PFilt(:, :, end)), 0))'; row.coefCentre = cm; row.coefScale = cs; row.biasSmoothMean = mean(bsm);
end

function nm = coefNames(sp)
% names of the design columns in design order
h = strings(1, 0); lt = ["T", "R", "I"]; use = [contains(sp.reg, "T"), contains(sp.reg, "R"), contains(sp.reg, "I")];
if sp.reg ~= "none", for l = 1:sp.L, h = [h, lt(use) + l]; end, end %#ok<AGROW>
switch sp.drive, case "none", case "cumR2", h = [h, "cumRewarded", "cumUnrewarded"]; otherwise, h = [h, sp.drive]; end
h = [h, erase(sp.cov, "preCue_")];
switch sp.block
    case "none", nm = ["bias", h];
    case "bias", nm = ["biasShort", "biasLong", h];
    case "all",  nm = ["biasShort", h + "_short", "biasLong", h + "_long"];
end
end

function [X, yy, raw, idx, z, cm, cs] = regDesign(y, R, dl, Z, sp, info, nc)
% rows are trials max(4, L + 1)..n, so that models with up to 3 lags score the same trials. nc: last trial that
% enters the centring constants of 'scaling' "session" (default: all trials)
n = numel(y); idx = (max(4, sp.L + 1):n)'; yt = y; if sp.scale == "log", yt = log(y); end
yy = yt(idx); raw = zeros(numel(idx), 0); use = [contains(sp.reg, "T"), contains(sp.reg, "R"), contains(sp.reg, "I")];
if sp.reg ~= "none"
    for l = 1:sp.L, Tl = yt(idx - l); Rl = R(idx - l); c = [Tl, Rl, Tl .* Rl]; raw = [raw, c(:, use)]; end %#ok<AGROW>
end
switch sp.drive
    case "cumR", c = cumsum(R); raw = [raw, c(idx - 1)];
    case "cumR2", c1 = cumsum(R > 0); c2 = cumsum(R < 0); raw = [raw, c1(idx - 1), c2(idx - 1)];
    case {"leak5", "leak20", "leak50"}, tc = double(erase(sp.drive, "leak")); c = filter(1, [1, -(1 - 1 / tc)], R); raw = [raw, c(idx - 1)];
end
if ~isempty(sp.cov), raw = [raw, Z(idx, :)]; end
z = false(numel(idx), 1); if max(dl) - min(dl) > 0.2, z = dl(idx) > (min(dl) + max(dl)) / 2; end
X = []; cm = []; cs = [];
if ~isempty(info)
    if sp.scaling == "session"
        % centred on the mean over the design rows of the session, own units, undefined values at the mean
        cr = true(numel(idx), 1); if nargin > 6 && ~isempty(nc), cr = idx <= nc; end
        mu = mean(raw(cr, :), 1, 'omitnan'); mu(isnan(mu)) = 0; if isempty(raw), mu = zeros(1, 0); end, sd = ones(size(mu)); Hs = raw - mu; Hs(isnan(Hs)) = 0;
    else
        mu = info.mu; sd = info.sd; Hs = (raw - mu) ./ sd; if ~isempty(sp.cov), Hs(isnan(Hs)) = 0; end
    end
    z1 = double(z); z0 = 1 - z1;
    switch sp.block
        case "none", X = [ones(numel(idx), 1), Hs]; cm = [0, mu]; cs = [1, sd];
        case "bias", X = [z0, z1, Hs]; cm = [0, 0, mu]; cs = [1, 1, sd];
        case "all",  X = [z0, Hs .* z0, z1, Hs .* z1]; cm = [0, mu, 0, mu]; cs = [1, sd, 1, sd];
    end
end
end

function [info, X, yy, Xa, ya, lay] = prepare(y, R, dl, Z, sp)
% regressor scaling and least-squares starting coefficients from the pooled fitting sessions
ns = numel(y); raw = cell(ns, 1); yy = cell(ns, 1); X = cell(ns, 1);
for s = 1:ns, [~, yy{s}, raw{s}] = regDesign(y{s}, R{s}, dl{s}, Z{s}, sp, []); end
A = vertcat(raw{:}); info.mu = mean(A, 1); info.sd = std(A, 0, 1);
if any(isnan(A(:))), info.mu = mean(A, 1, 'omitnan'); info.sd = std(A, 0, 1, 'omitnan'); info.mu(isnan(info.mu)) = 0; info.sd(isnan(info.sd)) = 1; end
info.sd(info.sd == 0) = 1; if isempty(A), info.mu = zeros(1, 0); info.sd = zeros(1, 0); end, if ~sp.centre, info.mu = zeros(size(info.mu)); end
for s = 1:ns, X{s} = regDesign(y{s}, R{s}, dl{s}, Z{s}, sp, info); end
Xa = vertcat(X{:}); ya = vertcat(yy{:}); d = size(Xa, 2); dh = size(A, 2); info.b0 = (Xa' * Xa + 1e-6 * eye(d)) \ (Xa' * ya);
switch sp.block
    case "none", info.biasCols = 1; lay = [1, 1 + (1:dh)];
    case "bias", info.biasCols = [1 2]; lay = [1, 1, 1 + (1:dh)];
    case "all",  info.biasCols = [1, dh + 2]; lay = [1, 1 + (1:dh), 1, 1 + (1:dh)];
end
% a bias column that is empty in the fitting sessions starts at the other block's bias
bc = info.biasCols; em = all(Xa(:, bc) == 0, 1); if any(em) && ~all(em), info.b0(bc(em)) = mean(info.b0(bc(~em))); end
end

function h = fitOne(y, R, dl, Z, sp)
% one-component model: maximum likelihood of the one-step-ahead predictions, fminsearch, two starts
ns = numel(y); [info, X, yy, Xa, ya, lay] = prepare(y, R, dl, Z, sp); d = size(Xa, 2);
switch sp.which
    case "none", grp = zeros(d, 1);
    case "bias", grp = double(lay(:) == 1);
    case "all",  grp = lay(:);
    case "hist", grp = lay(:) - 1; grp(lay(:) > max(lay) - numel(sp.cov)) = 0;      % covariate coefficients stay constant
end
nG = max(grp); rob = sp.noise ~= "gauss"; lap = sp.noise == "laplace"; fv = [inf inf]; tb = []; s0 = var(ya - Xa * info.b0);
for a = 1:2
    v0 = 10^(-2 * a); t0 = [log(0.1), log(v0) * ones(1, nG)]; if rob, t0 = [t0, log(0.6 * s0), log(3)]; end %#ok<AGROW>
    if lap, t0(end) = []; t0(end) = log(s0); end
    [t, fv(a)] = fminsearch(@(t) nll(t), t0, optimset('Display', 'off', 'MaxFunEvals', 400 * numel(t0), 'MaxIter', 400 * numel(t0), 'TolX', 1e-3, 'TolFun', 1e-3));
    if fv(a) <= min(fv), tb = t; end
    if nG == 0 && ~rob, fv(2) = fv(1); break; end
end
[fb, h] = nll(tb); h.p0 = h.p0 * ones(d, 1); h.eta = zeros(0, 1); h.rate = NaN; h.nW = Inf; h.nR = Inf; h.gap = abs(fv(1) - fv(2)); h.objective = fb; h.nFitRows = numel(ya); h.info = info;
    function [f, h] = nll(t)
        lo = [-12, -25 * ones(1, nG)]; hi = [6, 2 * ones(1, nG)]; if rob, lo = [lo, log(s0) - 8, log(0.5)]; hi = [hi, log(s0) + 3, log(60)]; end
        if lap, lo(end) = []; hi(end) = []; end
        t = min(max(t, lo), hi); p0 = exp(t(1)); v = zeros(d, 1); for j = 1:nG, v(grp == j) = exp(t(1 + j)); end
        if rob
            if lap, s2 = exp(t(end)); nu = 0; else, s2 = exp(t(end - 1)); nu = 2 + exp(t(end)); end
            f = 0; for q = 1:ns, K = ttKalmanT(yy{q}, X{q}, v, info.b0, p0, s2, nu); f = f - K.ll; end
            h = struct('p0', p0, 'v', v, 's2', s2, 'nu', nu);
        else
            S1 = 0; S2 = 0; N = 0; for q = 1:ns, K = ttKalman(yy{q}, X{q}, v, info.b0, p0); S1 = S1 + K.S1; S2 = S2 + K.S2; N = N + K.n; end
            s2 = S2 / N; f = 0.5 * (S1 + N * log(s2) + N * (1 + log(2 * pi))); h = struct('p0', p0, 'v', v, 's2', s2, 'nu', Inf);
        end
    end
end

function h = fitMix(y, R, dl, Z, sp)
% two-component model: penalised maximum likelihood of the one-step-ahead predictions, fminsearch
ns = numel(y); [info, X, yy, Xa, ya] = prepare(y, R, dl, Z, sp); d = size(Xa, 2); zz = cell(ns, 1); ts = cell(ns, 1);
for s = 1:ns, [~, ~, ~, idx, zz{s}] = regDesign(y{s}, R{s}, dl{s}, Z{s}, sp, info); ts{s} = y{s}(idx); end
s0 = var(ya - Xa * info.b0); r00 = 1 / mean(vertcat(ts{:}));
os = @(k) optimset('Display', 'off', 'MaxFunEvals', k, 'MaxIter', k, 'TolX', 1e-3, 'TolFun', 1e-3);
switch sp.which, case "bias", vi = 1; case "hist", vi = 2:d - numel(sp.cov); case "none", vi = []; otherwise, vi = 1:d; end, nV = numel(vi);
mode = "const"; nE = 1; fv = [inf inf]; tb = [];
for a = 1:2
    t0 = [0, log(0.1), log(10^(-2 * a)) * ones(1, nV), log(0.5 * s0), log(0.1 * (2 * a - 1) / (1 - 0.1 * (2 * a - 1))), log(r00)];
    [t, fv(a)] = fminsearch(@(t) nll(t), t0, os(300 * numel(t0))); if fv(a) <= min(fv), tb = t; end
end
% starting coefficients by weighted least squares with the posterior probabilities of the log-normal component
[~, h] = nll(tb); q = cell(ns, 1); for s = 1:ns, K = run(h, s); q{s} = K.q; end
qa = vertcat(q{:}); info.b0 = (Xa' * (qa .* Xa) + 1e-6 * eye(d)) \ (Xa' * (qa .* ya));
tb = fminsearch(@(t) nll(t), tb, os(200 * numel(tb))); [fb, h] = nll(tb); gap = abs(fv(1) - fv(2));
switch sp.mix
    case "online"
        mode = "online"; t2 = fminsearch(@(t) nll(t), [tb, log(50), log(50)], os(250 * (numel(tb) + 2))); [fb, h] = nll(t2); gap = 0;
    case "hist"
        mode = "hist"; nE = d + 1; base = tb; nb = 3 + nV; e0 = [tb(nb + 1), zeros(1, d)];
        ee = fminsearch(@(e) nll([base(1:nb), e, base(end)]), e0, os(200 * nE)); t3 = fminsearch(@(t) nll(t), [base(1:nb), ee, base(end)], os(120 * (nb + 1 + nE))); [fb, h] = nll(t3); gap = 0;
end
h.nu = Inf; h.gap = gap; h.objective = fb; h.nFitRows = numel(ya); h.info = info;
    function K = run(h, s)
        Z = zmat(X{s}, zz{s}, mode); w0 = 1 ./ (1 + exp(-Z * h.eta(:))); w0 = min(max(w0, 1e-4), 0.95);
        K = ttKalmanMix(yy{s}, X{s}, h.v, info.b0, h.p0, h.s2, w0, h.rate, ts{s}, h.nW, h.nR);
    end
    function [f, h] = nll(t)
        lo = [-12, -12, -25 * ones(1, nV), log(s0) - 8, -7, -5 * ones(1, nE - 1), log(0.02)]; hi = [6, 6, 2 * ones(1, nV), log(s0) + 3, 3, 5 * ones(1, nE - 1), log(20)];
        if mode == "online", lo = [lo, 0, 0]; hi = [hi, log(1e5), log(1e5)]; end
        t = min(max(t, lo), hi); v = zeros(d, 1); lv = t(3:2 + nV); v(vi) = exp(lv); eta = t(4 + nV:3 + nV + nE);
        h = struct('p0', [exp(t(1)); exp(t(2)) * ones(d - 1, 1)], 'v', v, 's2', exp(t(3 + nV)), 'eta', eta(:), 'rate', exp(t(4 + nV + nE)), 'nW', Inf, 'nR', Inf);
        if mode == "online", h.nW = exp(t(end - 1)); h.nR = exp(t(end)); end
        f = 0.5 * (t(1) / 3)^2 + 0.5 * sum(((lv - log(1e-3)) / 3).^2) + 0.5 * sum((eta(2:end) / 3).^2);
        for s = 1:ns, K = run(h, s); f = f - K.ll; end
    end
end

function Z = zmat(X, z, mode)
if mode == "hist", Z = [X, double(z)]; else, Z = ones(size(X, 1), 1); end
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
