function ok = test_hier()
%TEST_HIER  Tests of the hierarchical regressions (src/hier) on simulated cohorts.
%
%   ok = test_hier()
%
%   Cohort A: ttHierSimulate, 24 animals in two lines with two groups each, 11 sessions of 200
%   trials, a group effect in line L1 (intercept +0.6 and reward1 -0.08 in delayLate and fixed),
%   none in line L2.
%   1. ttHierFit, phase fixed effects: the slopes of logLick1 and reward1 and the intercept per
%      phase against the phase means of the generating session coefficients (after the
%      standardisation of the fit), and the per-session intercepts against the generating ones.
%   2. ttHierPredict: one row per design row, unique keys, mean log density equal to fit.llFit.
%   3. ttHierGroupTest with stratum = line: the estimates of the generating group effects, the
%      permutation p values of line L1 (joint, and of reward1) below 0.05 and of line L2 (joint,
%      intercept, reward1) above 0.05, no EM iteration and the variance components of the fit.
%      With 'refit', true: the estimates, p of line L1 below 0.05, and the variance components
%      and scale parameters of the extended model against the generating values.
%   4. Permutation path: with the observed labels and their complement supplied as the two draws,
%      the estimates of the draws are the observed estimate and its negative.
%   5. One animal: no upper level, finite coefficients, and the dynamic fit runs.
%   6. Before-cue covariates: error when the columns are absent, "auto" falls back to history and
%      within-session terms.
%   7. ttHierCoefTable feeds ttGroupCompare.
%   Cohort B: 10 animals with an intercept random walk of step SD 0.03, last 30 % of every session
%   held out.
%   8. ttHierDyn: analytic gradient against central differences, estimated step SD, and a
%      held-out log density above that of the static fit.
%   9. ttFitCohort: files, one row per trial with unique keys, group test tables.
root = fileparts(fileparts(mfilename('fullpath'))); run(fullfile(root, 'ttSetup.m')); ok = true;
D = ttHierSimulate('nAnimals', 24, 'nTrials', 200, 'seed', 2); tr = D.truth; tq = tr.sessions;
fit = ttHierFit(D, 'fixedEffects', "phase", 'verbose', false);
st = fit.standardisation; [~, k] = ismember(tq.phase, st.phases); [~, loc] = ismember(fit.sessions.session, tq.session); tq = tq(loc, :); k = k(loc);
slope = tq.coef .* st.sd(k, :); icpt = tq.intercept + sum(tq.coef .* st.mu(k, :), 2); e = zeros(3, numel(st.phases));
for j = 1:numel(st.phases), e(:, j) = fit.B(1:3, j) - [mean(icpt(k == j)); mean(slope(k == j, 1:2), 1)']; end
ok = check(isequal(fit.names(2:end), tr.names) && max(abs(e(1, :))) < 0.06 && max(max(abs(e(2:3, :)))) < 0.03 && corr(fit.sessions.theta(:, 1), icpt) > 0.98 && fit.nIter <= 200, ...
    sprintf('ttHierFit: fixed effects (largest error: intercept %.3f log s, lag-1 slopes %.3f) and session intercepts (r = %.3f)', max(abs(e(1, :))), max(max(abs(e(2:3, :)))), corr(fit.sessions.theta(:, 1), icpt))) && ok;
[P, S] = ttHierPredict(D, fit);
ok = check(height(P) == fit.nRows && numel(unique(P.session + "|" + P.trialNum)) == height(P) && abs(mean(P.logLik) - fit.llFit) < 1e-10 && all(P.pred > 0 & P.pred < 20) && all(P.cdf >= 0 & P.cdf <= 1) ...
    && height(S) == height(D.sessions) && sum(D.trials.cued) - height(P) == 3 * height(S), 'ttHierPredict: rows, keys, log density') && ok;
G = ttHierGroupTest(D, fit, 'pairs', ["L1_mut", "L1_wt"; "L2_mut", "L2_wt"], 'stratum', "line", 'nPerm', 300, 'verbose', false);
E = G.effects; T = G.tests; pj = @(T, a, c) T.pPerm(T.groupA == a & T.coef == c & T.phase == "all"); pn = [pj(T, "L2_mut", "all"), pj(T, "L2_mut", "intercept"), pj(T, "L2_mut", "reward1")];
[okE, msg] = effectsOK(G, tr);
ok = check(okE && height(E) == 2 * 4 * 12 && all(E.nAnimalsA == 6 & E.nAnimalsB == 6), "ttHierGroupTest: " + msg) && ok;
ok = check(pj(T, "L1_mut", "all") < 0.05 && pj(T, "L1_mut", "reward1") < 0.05 && all(pn > 0.05) && G.fit.nIter == 0 && isequal(G.fit.sdUpper, fit.sdUpper), ...
    sprintf('ttHierGroupTest: permutation p, line with an effect %.3f (reward1 %.3f), line without %.3f (intercept %.3f, reward1 %.3f)', pj(T, "L1_mut", "all"), pj(T, "L1_mut", "reward1"), pn)) && ok;
Gr = ttHierGroupTest(D, fit, 'pairs', G.pairs, 'stratum', "line", 'nPerm', 300, 'refit', true, 'verbose', false); Tr = Gr.tests; [okE, msg] = effectsOK(Gr, tr);
ok = check(okE && pj(Tr, "L1_mut", "all") < 0.05 && pj(Tr, "L1_mut", "reward1") < 0.05 && Gr.fit.nIter > 0, sprintf('ttHierGroupTest with refit: %s, permutation p of the line with an effect %.3f', msg, pj(Tr, "L1_mut", "all"))) && ok;
gf = Gr.fit; sc = gf.scale.phase; sdS = gf.sdSession(:, 1);
ok = check(abs(gf.sdUpper(1) - tr.sdAnimal) < 0.1 && max(abs(sdS - tr.sdSession)) < 0.1 && max(abs(exp(sc.logSigma) / tr.sigma - 1)) < 0.15 && max(abs(1 ./ (1 + exp(-sc.logitPi)) - tr.pi)) < 0.04 && max(abs(log(exp(sc.logLambda) / tr.lambda))) < log(1.4), ...
    sprintf('variance components: intercept SD over animals %.3f (0.25), over sessions %.3f to %.3f (0.30), sigma %.3f to %.3f (0.30)', gf.sdUpper(1), min(sdS), max(sdS), min(exp(sc.logSigma)), max(exp(sc.logSigma)))) && ok;
A = unique(D.sessions(ismember(D.sessions.group, G.pairs(:)), {'animal', 'group'})); first = ismember(A.group, G.pairs(:, 1));
G2 = ttHierGroupTest(D, fit, 'pairs', G.pairs, 'stratum', "line", 'permLabels', table(A.animal, [first, ~first], 'VariableNames', {'animal', 'isFirst'}), 'verbose', false);
ok = check(max(abs(G2.effects.estimate - E.estimate)) < 1e-10 && max(abs(G2.effects.sdPerm - sqrt(2) * abs(E.estimate))) < 1e-8 && all(G2.effects.nPerm == 2), 'ttHierGroupTest: supplied draws reproduce the estimate and its negative') && ok;
D1 = struct('trials', D.trials(D.trials.animal == "SIM02", :), 'sessions', D.sessions(D.sessions.animal == "SIM02", :));
f1 = ttHierFit(D1, 'fixedEffects', "phase", 'verbose', false); d1 = ttHierDyn(D1, f1, 'maxIter', 5, 'checkGradient', true, 'verbose', false);
ok = check(isempty(f1.units.unit) && all(isnan(f1.sdUpper)) && all(isfinite(f1.sessions.theta(:))) && all(isfinite(f1.seB(:))) && height(f1.sessions) == 11 && d1.gradCheck < 1e-5 && d1.objective <= d1.objective0, ...
    'one animal: static and dynamic fits without an upper level') && ok;
Dn = D; Dn.trials = removevars(Dn.trials, 'preCue_itiLicks'); id = "";
try, ttHierFit(Dn, 'regressors', "history+preCue", 'verbose', false); catch err, id = string(err.identifier); end
fn = ttHierFit(Dn, 'fixedEffects', "constant", 'maxIter', 5, 'verbose', false);
ok = check(id == "ttHier:covariates" && isequal(fn.names, ["intercept", "logLick1", "reward1", "logLick2", "reward2", "logTrialNum", "cumRewards"]), 'before-cue covariates: error when a column is absent, default without them') && ok;
C = ttHierCoefTable(Gr.fit); Gc = ttGroupCompare(C, 'intercept', 'L1_mut', 'L1_wt', 'by', 'phase', 'nBoot', 200, 'nPerm', 200);
ok = check(height(C) == 264 && all(ismember(["animal", "group", "phase", "intercept", "intercept_sd", "reward1", "sigma", "pi", "lambda"], string(C.Properties.VariableNames))) && height(Gc) == 4, 'ttHierCoefTable: layout for ttGroupCompare') && ok;
% cohort B: random-walk intercept, last 30 % of every session held out
Db = ttHierSimulate('nAnimals', 10, 'nTrials', 250, 'seed', 5, 'drift', 0.03, 'groupEffect', struct('group', {}, 'phase', {}, 'coef', {}, 'value', {})); inFit = Db.trials.trialNum <= 175;
H = ttFitCohort(Db, tempname, 'fitOptions', {'fitRows', inFit, 'regressors', "history+preCue", 'fixedEffects', "phase", 'maxIter', 100}, 'dynOptions', {'maxIter', 40, 'checkGradient', true}, ...
    'pairs', ["L1_mut", "L1_wt"], 'groupOptions', {'nPerm', 20}, 'verbose', false);
sd = H.dynamic.step.stepSD;
ok = check(H.dynamic.gradCheck < 1e-5 && H.dynamic.objective < H.dynamic.objective0 && all(sd > 0.015 & sd < 0.06) && H.dynamic.llHeldOut > H.static.llHeldOut + 0.02, ...
    sprintf('ttHierDyn: gradient (%.1e), step SD %.3f to %.3f (0.03), held-out log density %.3f against %.3f (static)', H.dynamic.gradCheck, min(sd), max(sd), H.dynamic.llHeldOut, H.static.llHeldOut)) && ok;
t = H.trials; nd = sum(isfinite(t.hier_pred));
ok = check(all(isfile(H.files)) && height(t) == height(Db.trials) && numel(unique(t.session + "|" + t.trialNum)) == height(t) && nd == H.static.nRows && sum(isfinite(t.hierDyn_pred)) == nd ...
    && isequal(t.hier_inFit(isfinite(t.hier_pred)) == 1, inFit(isfinite(t.hier_pred))) && height(H.sessions) == 110 && height(H.sessionsDyn) == 110 && ~isempty(H.group.tests) && height(H.summary) == 2 ...
    && all(ismember(["static", "dynamic"], H.variance.model)), 'ttFitCohort: tables and files') && ok;
rmdir(fileparts(H.files(1)), 's');
if ok, fprintf('test_hier: all passed\n'); else, fprintf('test_hier: FAILURES\n'); end
end
function [ok, msg] = effectsOK(G, tr)
% estimates of the generating group effects of line L1 in delayLate and fixed
E = G.effects; gs = G.fit.standardisation; pl = @(c, ph) E(E.groupA == "L1_mut" & E.coef == c & E.phase == ph, :); x1 = pl("intercept", "delayLate"); x2 = pl("intercept", "fixed");
r1 = pl("reward1", "delayLate"); r2 = pl("reward1", "fixed"); sdR = gs.sd(ismember(gs.phases, ["delayLate", "fixed"]), tr.names == "reward1");
ok = abs(x1.estimate - 0.6) < 3 * x1.se && abs(x2.estimate - 0.6) < 3 * x2.se && max(abs([r1.estimate; r2.estimate] + 0.08 * sdR)) < 0.03;
msg = sprintf('group effects (intercept %.2f and %.2f for 0.6, reward1 %.3f and %.3f for %.3f and %.3f)', x1.estimate, x2.estimate, r1.estimate, r2.estimate, -0.08 * sdR(1), -0.08 * sdR(2));
end
function ok = check(cond, name)
ok = logical(cond); if ok, fprintf('  pass  %s\n', name); else, fprintf('  FAIL  %s\n', name); end
end
