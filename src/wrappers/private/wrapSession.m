function R = wrapSession(T, dropped, Z, rl, reg, sreg, settings)
%WRAPSESSION  Result structure of one session from the fits of the four branches.
%
%   R = wrapSession(T, dropped, Z, rl, reg, sreg, settings)
%
%   T        trial table of the session (wrapInput columns), sorted by trialNum
%   dropped  logical, trials removed from the start of the session
%   Z        wrapDist output for the fitted trials (cued and not dropped, in trial order)
%   rl       struct array: label, model, theta, sd, fit (structure with field exitflag),
%            prior (description), cols, dens (wrapRL)
%   reg      struct array: label, spec, S (ttRegFitSessions session row), settings, cols, dens (wrapReg)
%   sreg     struct array: label, name, S (ttStaticRegFit session row), info, cols, dens (wrapStatic)
%   A model that was not fitted to the session has cols with no rows (and theta NaN or S empty), so
%   its columns are NaN and its log-likelihood is NaN.
%   R.trials one row per trial of the session, R.fits one row per fit, R.params one row per fitted
%   quantity, R.density the mean fitted density of every model (see ttFitSessionAll).
n = height(T); fit = T.cued & ~dropped; nF = sum(fit); ses = T.session(1);
T.dropped = dropped; T.fitted = fit; T.fitIndex = nan(n, 1); T.fitIndex(fit) = 1:nF; T.last30 = fit & T.fitIndex > round(0.7 * nF);
v = string(T.Properties.VariableNames); cv = v(startsWith(v, "preCue_")); T = T(:, [v(~startsWith(v, "preCue_")), cv]);
for v = ["pEarly", "pEarlyBlock", "logLik", "blockDelay", "pit"], c = nan(n, 1); c(fit) = Z.(v); T.("dist_" + v) = c; end
fits = {}; prm = {}; xg = Z.curves{1}.x; dn = table(xg, Z.curves{1}.total, 'VariableNames', {'x', 'dist'});
for u = 1:height(Z.units)
    r = Z.units(u, :); sc = score(T, repmat(r.predMedian, n, 1), T.dist_logLik); if u > 1, sc = struct('mae', NaN, 'r', NaN, 'rLog', NaN, 'lpd', NaN, 'k', 0); end
    fits{end+1} = fitRow(ses, "dist", Z.family, Z.family, r.unit, r.nTrials, r.nParam, r.logLik, r.BIC, sc); %#ok<AGROW>
end
prm{end+1} = paramRows(ses, "dist", Z.family, Z.family, Z.params.unit, Z.params.param, Z.params.value, nan(height(Z.params), 1));
for k = 1:numel(rl)
    pre = "rl_" + rl(k).label + "_"; T = addCols(T, rl(k).cols, pre); nm = string(rl(k).model.names(:)); dn.("rl_" + rl(k).label) = rl(k).dens;
    nt = height(rl(k).cols); ll = sum(rl(k).cols.logLik); if nt == 0, ll = NaN; end; np = rl(k).model.nParam; sc = score(T, T.(pre + "predMedian"), T.(pre + "logLik"));
    fits{end+1} = fitRow(ses, "rl", rl(k).model.shortName, rl(k).label, "session", nt, np, ll, -2 * ll + np * log(nt), sc); %#ok<AGROW>
    sd = rl(k).sd(:); if numel(sd) ~= np, sd = nan(np, 1); end
    prm{end+1} = paramRows(ses, "rl", rl(k).model.shortName, rl(k).label, "session", [nm; "exitflag"], [rl(k).theta(:); rl(k).fit.exitflag], [sd; NaN]); %#ok<AGROW>
end
for k = 1:numel(reg)
    pre = "reg_" + reg(k).label + "_"; T = addCols(T, reg(k).cols, pre); S = reg(k).S; dn.("reg_" + reg(k).label) = reg(k).dens;
    ll = sum(reg(k).cols.logLik); if isempty(S), ll = NaN; end; sc = score(T, T.(pre + "pred"), T.(pre + "logLik"));
    fits{end+1} = fitRow(ses, "reg", reg(k).spec.name, reg(k).label, "session", height(reg(k).cols), NaN, ll, NaN, sc); %#ok<AGROW>
    q = ["p0Bias", "p0Hist", "vBias", "s2", "nu", "wExp", "rateExp", "ll", "mae", "rLog", "ll30", "mae30", "rLog30", "biasSmoothMean"]; v = nan(numel(q), 1); sd = v;
    if ~isempty(S), v = arrayfun(@(c) double(S.(c)), q)'; q = [q, "coef_" + S.coefNames]; v = [v; S.coef']; sd = [sd; S.coefSD']; end %#ok<AGROW>
    prm{end+1} = paramRows(ses, "reg", reg(k).spec.name, reg(k).label, "session", q', v, sd); %#ok<AGROW>
end
for k = 1:numel(sreg)
    pre = "sreg_" + sreg(k).label + "_"; T = addCols(T, sreg(k).cols, pre); S = sreg(k).S; dn.("sreg_" + sreg(k).label) = sreg(k).dens;
    ll = sum(sreg(k).cols.logLik); np = NaN; nt = height(sreg(k).cols); if isempty(S), ll = NaN; else, np = numel(S.coef) + 2 + isinf(S.nu); end; sc = score(T, T.(pre + "pred"), T.(pre + "logLik"));
    fits{end+1} = fitRow(ses, "sreg", sreg(k).name, sreg(k).label, "session", nt, np, ll, -2 * ll + np * log(nt), sc); %#ok<AGROW>
    q = ["scale", "nu", "wExp", "rateExp", "tau", "ll", "mae", "rLog", "ll30", "mae30", "rLog30"]; v = nan(numel(q), 1); sd = v;
    if ~isempty(S), v = arrayfun(@(c) double(S.(c)), q)'; q = [q, "coef_" + S.coefNames]; v = [v; S.coef']; sd = [sd; S.coefSD']; end %#ok<AGROW>
    prm{end+1} = paramRows(ses, "sreg", sreg(k).name, sreg(k).label, "session", q', v, sd); %#ok<AGROW>
end
Zs = rmfield(Z, {'pEarly', 'pEarlyBlock', 'logLik', 'blockDelay', 'pit'});
RL = struct('label', {}, 'shortName', {}, 'description', {}, 'names', {}, 'theta', {}, 'sd', {}, 'prior', {}, 'exitflag', {});
for k = 1:numel(rl), RL(k) = struct('label', rl(k).label, 'shortName', string(rl(k).model.shortName), 'description', string(rl(k).model.description), 'names', {rl(k).model.names}, 'theta', rl(k).theta(:)', 'sd', rl(k).sd(:)', 'prior', rl(k).prior, 'exitflag', rl(k).fit.exitflag); end
RG = struct('label', {}, 'name', {}, 'S', {}, 'settings', {});
for k = 1:numel(reg), RG(k) = struct('label', reg(k).label, 'name', reg(k).spec.name, 'S', reg(k).S, 'settings', reg(k).settings); end
SG = struct('label', {}, 'name', {}, 'S', {}, 'info', {});
for k = 1:numel(sreg), SG(k) = struct('label', sreg(k).label, 'name', sreg(k).name, 'S', sreg(k).S, 'info', sreg(k).info); end
R = struct('session', ses, 'animal', T.animal(1), 'trials', T, 'fits', vertcat(fits{:}), 'params', vertcat(prm{:}), 'dist', Zs, 'rl', RL, 'reg', RG, 'sreg', SG, 'density', dn, 'settings', settings);
end

function T = addCols(T, C, pre)
[tf, loc] = ismember(T.trialNum, C.trialNum);
for v = string(C.Properties.VariableNames), if v == "trialNum", continue; end; c = nan(height(T), 1); c(tf) = C.(v)(loc(tf)); T.(pre + v) = c; end
end

function s = score(T, pred, lp)
% scores on the last 30 % of the fitted trials: median absolute error (s), correlation of prediction and lick
% time, correlation of log prediction and log lick time, mean log density of the lick time
m = T.last30 & isfinite(pred) & isfinite(lp); k = sum(m); y = T.lickTime(m); p = pred(m);
s = struct('mae', median(abs(y - p)), 'r', NaN, 'rLog', NaN, 'lpd', mean(lp(m)), 'k', k);
if k > 5 && std(p) > 1e-9, s.r = corr(p, y); s.rLog = corr(log(p), log(y)); end
end

function t = fitRow(ses, branch, model, label, unit, n, np, ll, bic, s)
t = table(string(ses), string(branch), string(model), string(label), string(unit), n, np, ll, ll / n, bic, s.mae, s.r, s.k, s.rLog, s.lpd, ...
    'VariableNames', {'session', 'branch', 'model', 'label', 'unit', 'nTrials', 'nParam', 'logLik', 'llPerTrial', 'BIC', 'mae30', 'r30', 'nScored30', 'rLog30', 'lpd30'});
end

function t = paramRows(ses, branch, model, label, unit, param, value, sd)
m = numel(value); if isscalar(string(unit)), unit = repmat(string(unit), m, 1); end
t = table(repmat(string(ses), m, 1), repmat(string(branch), m, 1), repmat(string(model), m, 1), string(unit(:)), string(param(:)), value(:), sd(:), repmat(string(label), m, 1), ...
    'VariableNames', {'session', 'branch', 'model', 'unit', 'param', 'value', 'sd', 'label'});
end
