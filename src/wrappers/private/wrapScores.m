function [S, Pt] = wrapScores(F, trialNum, y)
%WRAPSCORES  Scores of every model of one fit set of a session, and the table of its predictions.
%
%   [S, Pt] = wrapScores(F, trialNum, y)
%
%   F         fit set: Z (wrapDist), rl, sreg, reg (struct arrays with label and cols as in
%             wrapSession), split (logical) and nFit (number of leading fitted trials that entered
%             the fit)
%   trialNum  trial numbers of the n fitted trials, y their lick times (s)
%   S, one row per model: branch, label, and
%     mae30, r30, rLog30, lpd30, nScored30   on the scored trials of the last 30 %: fitted trials
%                 after the first round(0.7 n), and for a split fit also after the first nFit
%     maeAll, rLogAll, lpdAll, nScoredAll    on all fitted trials (NaN for a split fit)
%   mae: median |lick time - predicted median| (s). r, rLog: correlation of predicted median with
%   lick time, and of their logs (NaN with 5 or fewer trials or a constant prediction). lpd: mean
%   log density of the lick time (log 1/s). A trial counts when prediction and density are finite.
%   Pt, one row per fitted trial: trialNum, lickTime, inFit (trial entered the fit), scored (trial
%   of the last 30 % that entered no fit), and per model <branch>_<label>_pred (predicted median,
%   s) and <branch>_<label>_logLik (log 1/s). The distribution has the columns dist_pred, dist_logLik.
n = numel(y); y = y(:); idx = (1:n)'; m30 = idx > round(0.7 * n); inFit = true(n, 1);
if F.split, inFit = idx <= F.nFit; m30 = m30 & ~inFit; end
Pt = table(trialNum(:), y, inFit, m30, 'VariableNames', {'trialNum', 'lickTime', 'inFit', 'scored'}); rows = {};
add("dist", F.Z.family, "dist_", repmat(F.Z.units.predMedian(1), n, 1), F.Z.logLik);
for k = 1:numel(F.rl), [p, l] = place(F.rl(k).cols, "predMedian"); add("rl", F.rl(k).label, "rl_" + F.rl(k).label + "_", p, l); end
for k = 1:numel(F.sreg), [p, l] = place(F.sreg(k).cols, "pred"); add("sreg", F.sreg(k).label, "sreg_" + F.sreg(k).label + "_", p, l); end
for k = 1:numel(F.reg), [p, l] = place(F.reg(k).cols, "pred"); add("reg", F.reg(k).label, "reg_" + F.reg(k).label + "_", p, l); end
S = vertcat(rows{:});
    function [p, l] = place(C, v)
        p = nan(n, 1); l = nan(n, 1); [tf, loc] = ismember(trialNum(:), C.trialNum); p(tf) = C.(v)(loc(tf)); l(tf) = C.logLik(loc(tf));
    end
    function add(branch, label, pre, p, l)
        Pt.(pre + "pred") = p; Pt.(pre + "logLik") = l; a = score(p, l, m30); b = score(p, l, true(n, 1));
        if F.split, b = struct('mae', NaN, 'r', NaN, 'rLog', NaN, 'lpd', NaN, 'k', 0); end
        rows{end+1} = table(string(branch), string(label), a.mae, a.r, a.k, a.rLog, a.lpd, b.mae, b.rLog, b.lpd, b.k, ...
            'VariableNames', {'branch', 'label', 'mae30', 'r30', 'nScored30', 'rLog30', 'lpd30', 'maeAll', 'rLogAll', 'lpdAll', 'nScoredAll'});
    end
    function s = score(p, l, m)
        m = m & isfinite(p) & isfinite(l); k = sum(m); yy = y(m); pp = p(m);
        s = struct('mae', median(abs(yy - pp)), 'r', NaN, 'rLog', NaN, 'lpd', mean(l(m)), 'k', k);
        if k > 5 && std(pp) > 1e-9, s.r = corr(pp, yy); s.rLog = corr(log(pp), log(yy)); end
    end
end
