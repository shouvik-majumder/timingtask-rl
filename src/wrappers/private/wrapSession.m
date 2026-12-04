function R = wrapSession(T, dropped, Z, rl, reg, settings)
%WRAPSESSION  Result structure of one session from the fits of the three branches.
%
%   R = wrapSession(T, dropped, Z, rl, reg, settings)
%
%   T        trial table of the session (wrapInput columns), sorted by trialNum
%   dropped  logical, trials removed from the start of the session
%   Z        wrapDist output for the fitted trials (cued and not dropped, in trial order)
%   rl       struct array: label, model, theta, fit (structure with field exitflag),
%            prior (description), cols (wrapRL)
%   reg      struct array: label, spec, S (ttRegFitSessions session row), settings, cols (wrapReg)
%   A model that was not fitted to the session has cols with no rows (and theta NaN or S empty), so
%   its columns are NaN and its log-likelihood is NaN.
%   R.trials one row per trial of the session, R.fits one row per fit, R.params one row per fitted
%   quantity (see ttFitSessionAll).
n = height(T); fit = T.cued & ~dropped; nF = sum(fit); ses = T.session(1);
T.dropped = dropped; T.fitted = fit; T.fitIndex = nan(n, 1); T.fitIndex(fit) = 1:nF; T.last30 = fit & T.fitIndex > round(0.7 * nF);
for v = ["pEarly", "pEarlyBlock", "logLik", "blockDelay"], c = nan(n, 1); c(fit) = Z.(v); T.("dist_" + v) = c; end
fits = {}; prm = {};
for u = 1:height(Z.units)
    r = Z.units(u, :); [mae, rr, k] = score(T, repmat(r.predMedian, n, 1)); if u > 1, mae = NaN; rr = NaN; k = 0; end
    fits{end+1} = fitRow(ses, "dist", Z.family, Z.family, r.unit, r.nTrials, r.nParam, r.logLik, r.BIC, mae, rr, k); %#ok<AGROW>
end
prm{end+1} = table(repmat(ses, height(Z.params), 1), repmat("dist", height(Z.params), 1), repmat(Z.family, height(Z.params), 1), Z.params.unit, Z.params.param, Z.params.value, 'VariableNames', {'session', 'branch', 'model', 'unit', 'param', 'value'});
for k = 1:numel(rl)
    pre = "rl_" + rl(k).label + "_"; T = addCols(T, rl(k).cols, pre); nm = string(rl(k).model.names(:));
    nt = height(rl(k).cols); ll = sum(rl(k).cols.logLik); if nt == 0, ll = NaN; end; np = rl(k).model.nParam; [mae, rr, m] = score(T, T.(pre + "predMedian"));
    fits{end+1} = fitRow(ses, "rl", rl(k).model.shortName, rl(k).label, "session", nt, np, ll, -2 * ll + np * log(nt), mae, rr, m); %#ok<AGROW>
    prm{end+1} = table(repmat(ses, np + 1, 1), repmat("rl", np + 1, 1), repmat(string(rl(k).model.shortName), np + 1, 1), repmat("session", np + 1, 1), [nm; "exitflag"], [rl(k).theta(:); rl(k).fit.exitflag], ...
        'VariableNames', {'session', 'branch', 'model', 'unit', 'param', 'value'}); %#ok<AGROW>
end
for k = 1:numel(reg)
    pre = "reg_" + reg(k).label + "_"; T = addCols(T, reg(k).cols, pre); S = reg(k).S;
    ll = sum(reg(k).cols.logLik); if isempty(S), ll = NaN; end; [mae, rr, m] = score(T, T.(pre + "pred"));
    fits{end+1} = fitRow(ses, "reg", reg(k).spec.name, reg(k).label, "session", height(reg(k).cols), NaN, ll, NaN, mae, rr, m); %#ok<AGROW>
    q = ["p0Bias", "p0Hist", "vBias", "s2", "nu", "wExp", "rateExp", "ll", "mae", "rLog", "ll30", "mae30", "rLog30"]; v = nan(numel(q), 1); if ~isempty(S), v = arrayfun(@(c) double(S.(c)), q)'; end
    prm{end+1} = table(repmat(ses, numel(q), 1), repmat("reg", numel(q), 1), repmat(reg(k).spec.name, numel(q), 1), repmat("session", numel(q), 1), q', v, ...
        'VariableNames', {'session', 'branch', 'model', 'unit', 'param', 'value'}); %#ok<AGROW>
end
Zs = rmfield(Z, {'pEarly', 'pEarlyBlock', 'logLik', 'blockDelay'});
RL = struct('label', {}, 'shortName', {}, 'description', {}, 'names', {}, 'theta', {}, 'prior', {}, 'exitflag', {});
for k = 1:numel(rl), RL(k) = struct('label', rl(k).label, 'shortName', string(rl(k).model.shortName), 'description', string(rl(k).model.description), 'names', {rl(k).model.names}, 'theta', rl(k).theta(:)', 'prior', rl(k).prior, 'exitflag', rl(k).fit.exitflag); end
RG = struct('label', {}, 'name', {}, 'S', {}, 'settings', {});
for k = 1:numel(reg), RG(k) = struct('label', reg(k).label, 'name', reg(k).spec.name, 'S', reg(k).S, 'settings', reg(k).settings); end
R = struct('session', ses, 'animal', T.animal(1), 'trials', T, 'fits', vertcat(fits{:}), 'params', vertcat(prm{:}), 'dist', Zs, 'rl', RL, 'reg', RG, 'settings', settings);
end

function T = addCols(T, C, pre)
[tf, loc] = ismember(T.trialNum, C.trialNum);
for v = string(C.Properties.VariableNames), if v == "trialNum", continue; end; c = nan(height(T), 1); c(tf) = C.(v)(loc(tf)); T.(pre + v) = c; end
end

function [mae, r, k] = score(T, pred)
% median absolute error (s) and correlation of prediction and lick time on the last 30 % of the fitted trials
m = T.last30 & isfinite(pred); k = sum(m); mae = median(abs(T.lickTime(m) - pred(m))); r = NaN;
if k > 5 && std(pred(m)) > 1e-9, r = corr(pred(m), T.lickTime(m)); end
end

function t = fitRow(ses, branch, model, label, unit, n, np, ll, bic, mae, r, k)
t = table(string(ses), string(branch), string(model), string(label), string(unit), n, np, ll, ll / n, bic, mae, r, k, ...
    'VariableNames', {'session', 'branch', 'model', 'label', 'unit', 'nTrials', 'nParam', 'logLik', 'llPerTrial', 'BIC', 'mae30', 'r30', 'nScored30'});
end
