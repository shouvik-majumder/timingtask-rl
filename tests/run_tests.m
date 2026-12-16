function ok = run_tests()
%RUN_TESTS  Consistency and round-trip tests of the library.
%
%   ok = run_tests()
%
%   1. ttGradCheck: scores, normalisation, CDF, simulate-then-forward consistency.
%   2. ttClassifyStage on constructed delay sequences.
%   3. ttLoadSession on a constructed processed structure and a constructed Bpod SessionData.
%   4. Round trip: a session simulated by the threshold-tracking actor is refitted and the learning
%      rate and location are recovered within tolerance.
%   5. ttDistFamilies: every family fits a log-normal + exponential sample and integrates to one.
%   6. ttRegFitSessions on sessions simulated by ttRegSimulate: settings fitted on the session
%      itself are recovered within tolerance and the filtered bias correlates with the generating
%      bias above 0.8 (two-component and Student-t models). Changing the lick time of trial t leaves
%      the predictions of trials up to t unchanged. Crossfold settings on three sessions.
%   7. ttStaticRegSession runs on a simulated session.
%   8. ttFitSessionAll on a simulated session with one trial without a lick: one row per trial,
%      unique keys, the columns of every branch, NaN on trials that are not fitted; with
%      dropFirst = 50, the first 50 trials are not fitted.
%   9. ttFitAnimalAll on a simulated animal with 3 sessions (two in one phase): one result per
%      session, regression settings crossfold within the phase of two sessions.
%  10. Before-cue covariates of ttLoadSession on a constructed Bpod SessionData (values) and on a
%      processed structure (NaN columns).
%  11. Covariate coefficients of the regressions: a session simulated by ttRegSimulate with two
%      covariates is refitted by ttStaticRegFit (both models) and by the dynamic regression, and
%      the coefficients are recovered within tolerance. Pooled prior of ttStaticRegFit on three
%      sessions. The smoothed bias correlates with the generating bias at least as the filtered one.
%  12. Covariate coefficients of a policy model: a session simulated by ttSimulate with two
%      covariate terms is refitted by ttFitSession and the coefficients are recovered.
%  13. Calls of the form used before the covariate options: model names, specifications and the
%      explicit model lists of ttFitSessionAll.
%  14. ttFitSessionAll with the preset "all" on a session with covariates: one fit row per model,
%      scores, coefficient SD, densities. ttFitDatasetAll on a simulated cohort of two animals:
%      tables, group labels, files, resume.
%  15. Scoring "split" of ttFitSessionAll: after a change of the lick time, outcome and covariates
%      of the final trial, the predictions of all earlier trials under the fits on the first 70 %
%      are unchanged (regressions and distribution exactly, the policy model within the tolerance
%      of its optimiser), while the predictions of the whole-session fits change. Scoring "none"
%      gives the scores of the whole-session fit on the last 30 %, and the per-trial columns and
%      parameters are equal in both modes.
%  16. Shuffle control on a session simulated with history and covariate effects: with 'shuffle'
%      "all" the correlation of log predicted median with log lick time of the fits to the shuffled
%      copy is near 0 while the session keeps it. "order" removes the history part and keeps the
%      covariate part, "covariates" leaves the model without covariates unchanged and brings the
%      model with covariates to it. Scoring "both" gives held-out scores near 0 for the copies.
%  17. ttFitAnimalAll with scoring "both": score columns of the session and of the shuffled copies,
%      wide columns of the summary.
%  18. ttCollectFits: the session results saved in a folder and its subfolders collected into
%      tables of sessions, trials, fits and parameters, a trial-table file as input of
%      ttFitSessionAll, csv files, the same tables from a cell array of results, and an error
%      that names the files when a session is saved twice.
%  19. Score columns of the wide tables with scoring "split": every column <branch>_<label>_<score>
%      of C.sessions (ttCollectFits), R.summary (ttFitAnimalAll) and R.sessions (ttFitDatasetAll)
%      equals the value of R.fits, and R.params has no row named after a score.
root = ttSetup(); ok = true;
ok = check(ttGradCheck(false), 'ttGradCheck') && ok;
ok = check(ttClassifyStage(0.1 * ones(200, 1), 200) == "cueAssociation", 'stage: cue association') && ok;
ok = check(ttClassifyStage(1.8 * ones(800, 1), 800) == "fixedDelay", 'stage: fixed delay') && ok;
ok = check(ttClassifyStage([0.5 * ones(300, 1); 0.6 * ones(300, 1); 0.7 * ones(300, 1)], 900) == "delayTraining", 'stage: delay training') && ok;
ok = check(ttClassifyStage([ones(400, 1); 3 * ones(400, 1)], 800) == "switching", 'stage: switching') && ok;
S = struct('numTrial', 5, 'Trial', struct('firstLickTime', [0.5 NaN 0.2 1.1 NaN], 'ResponseTypeVector', [1 2 0 1 3]), 'TrialSetting', struct('DelayPeriod', [0.4 0.4 0.4 0.4 0]));
T = ttLoadSession(S, 'animal', 'X', 'session', 'X_s1');
ok = check(isequal(T.cued', [true false true true false]) && isequal(T.noCue', [false false false false true]) && isequal(T.rewarded', [true false false true false]), 'ttLoadSession') && ok;
S.numTrimmedTrials = [3; 7]; T = ttLoadSession(S); ok = check(isequal(T.bpodTrial, T.trialNum + 3), 'ttLoadSession: Bpod trial number of a processed structure') && ok;
e = [NaN NaN]; tr = @(rw, nr, el, ns, lk) struct('States', struct('TrigTrialStart', [0 0.01], 'SamplePeriod', [1 1.5], 'Reward', rw, 'NoResponse', nr, 'EarlyLick', el, 'NoSoundTrial', ns), 'Events', struct('Port1In', lk));
SD = struct('nTrials', 4, 'RawEvents', struct('Trial', {{tr([2.5 2.6], e, e, e, [0.5 2.5 2.7]), tr(e, [5 5.1], e, e, []), tr(e, e, [1.8 1.9], e, 1.8), tr(e, e, e, [1 1.1], 1.4)}}), ...
    'TrialSettings', struct('GUI', {struct('DelayPeriod', 1, 'ProtocolType', 3)}));
SD.TrialSettings = repmat(SD.TrialSettings, 1, 4); T = ttLoadSession(SD);
ok = check(isnan(T.lickTime(2)) && max(abs(T.lickTime([1 3 4])' - [1.5 0.8 0.4])) < 1e-12 && isequal(T.outcome', [1 2 0 3]) && isequal(T.cued', [true false true false]) && isequal(T.bpodTrial', 1:4), 'ttLoadSession: Bpod SessionData') && ok;
model = ttModel('family', 'lnexp', 'timed', 'historyLearn', 'early', 'fixed', 'rule', 'threshold'); prior = ttPrior(model);
th = prior.mu; th(model.idx.b_z) = log(0.4); th(model.idx.sigma) = 0.25; th(model.idx.b_logr) = log(2); th(model.idx.b_ell) = log(0.1 / 0.9); th(model.idx.w_z_tau1) = 0.2; th(model.idx.w_z_R1) = -0.15; th(model.idx.alpha_up) = 0.08;
delay = reshape(repmat(linspace(0.4, 1.2, 8), 100, 1), [], 1); Ssim = ttSimulate(th, struct('delay', delay), model, 11);
thF = ttFitSession(struct('tau', Ssim.tau, 'R', Ssim.R), model, prior, 'nStarts', 3);
ok = check(abs(log(thF(model.idx.alpha_up)) - log(0.08)) < log(2.5) && abs(thF(model.idx.sigma) - 0.25) < 0.08, sprintf('round trip: alpha_up %.3f (true 0.08), sigma %.3f (true 0.25)', thF(model.idx.alpha_up), thF(model.idx.sigma))) && ok;
rs = RandStream('mt19937ar', 'Seed', 2); x = [exp(log(0.8) + 0.3 * randn(rs, 400, 1)); -log(rand(rs, 100, 1)) / 3];
fam = ttDistFamilies(); good = true;
for k = 1:numel(fam)
    try, thk = fam(k).fit(x, max(x) * 1.001); Z = integral(@(z) exp(fam(k).logpdf(z, thk, max(x) * 1.001)), 1e-6, 500); good = good && abs(Z - 1) < 0.02; catch, good = false; end
end
ok = check(good, 'ttDistFamilies: fits and normalisation') && ok;
B = ttRegSimulate('nTrials', 800, 'stepSD', 0.05, 'coefT', [0.15 0.05], 'coefR', [-0.05 0], 'sigma', 0.3, 'w', 0.15, 'rate', 3, 'seed', 1);
[P, S, st] = ttRegFitSessions({B}, 'settings', "self"); rb = corr(P.bias, B.trueBias(P.trialNum));
ok = check(rb > 0.8 && abs(S.s2 / 0.09 - 1) < 0.3 && abs(S.wExp - 0.15) < 0.07 && abs(log(S.rateExp / 3)) < log(1.6) && abs(log(S.vBias / (0.05^2 / 0.09))) < log(3), ...
    sprintf('dynamic regression TR2_mix, self: bias r %.2f, s2 %.3f (0.09), w %.3f (0.15), rate %.2f (3), v %.4f (%.4f)', rb, S.s2, S.wExp, S.rateExp, S.vBias, 0.05^2 / 0.09)) && ok;
Bc = B; Bc.tau(400) = 3 * Bc.tau(400); Bc.R(400) = 1 - Bc.R(400); Pc = ttRegFitSessions({Bc}, 'useSettings', st);
k = Pc.trialNum <= 400; ok = check(isequal(Pc.pred(k), P.pred(k)) && isequal(Pc.bias(k), P.bias(k)) && Pc.pred(find(~k, 1)) ~= P.pred(find(~k, 1)), 'dynamic regression: predictions are causal') && ok;
Bt = ttRegSimulate('nTrials', 800, 'stepSD', 0.05, 'coefT', [0.15 0.05], 'sigma', 0.25, 'nu', 4, 'w', 0, 'seed', 1);
[Pt, St] = ttRegFitSessions({Bt}, 'model', "TR2_log_t", 'settings', "self"); rt = corr(Pt.bias, Bt.trueBias(Pt.trialNum));
ok = check(rt > 0.8 && abs(log(St.s2 / 0.0625)) < log(1.5) && St.nu > 2 && St.nu < 15 && abs(log(St.vBias / (0.05^2 / 0.0625))) < log(3), ...
    sprintf('dynamic regression TR2_log_t, self: bias r %.2f, s2 %.4f (0.0625), nu %.1f (4), v %.4f (%.4f)', rt, St.s2, St.nu, St.vBias, 0.05^2 / 0.0625)) && ok;
Bs = arrayfun(@(i) ttRegSimulate('nTrials', 300, 'seed', 10 + i, 'session', sprintf('sim%d', i), 'sessionIndex', i), 1:3, 'UniformOutput', false);
[Px, Sx, stx] = ttRegFitSessions(Bs, 'settings', "crossfold");
ok = check(height(Sx) == 3 && numel(stx) == 2 && all(Sx.settingsMode == "crossfold") && all(isfinite(Sx.ll30)) && height(Px) == 3 * 297, 'dynamic regression: crossfold on 3 sessions') && ok;
Ss = ttStaticRegSession(B);
ok = check(height(Ss) == 6 && all(isfinite(Ss.ll30)) && all(Ss.mae30 > 0), 'static regressions within a session') && ok;
Bw = ttRegSimulate('nTrials', 300, 'delay', [ones(150, 1); 2 * ones(150, 1)], 'session', "wrap1", 'seed', 5); Bw.tau(10) = NaN;
t = ttFitSessionAll(Bw, 'nStarts', 1, 'verbose', false); F = t.fits; t = t.trials;
cols = ["dist_pEarly", "dist_pEarlyBlock", "rl_static_timedMedian", "rl_policyGradient_step", "rl_threshold_est", "rl_threshold_piEarly", "reg_TR2_mix_pred", "reg_TR2_log_t_bias"];
ok = check(height(t) == 300 && isequal(t.trialNum, (1:300)') && numel(unique(t.session + "|" + t.trialNum)) == 300 && all(ismember(cols, t.Properties.VariableNames)) && height(F) == 10 ...
    && isnan(t.rl_threshold_timedMedian(10)) && all(isfinite(t.rl_threshold_timedMedian(t.fitted))) && sum(isfinite(t.reg_TR2_mix_pred)) == 296, 'ttFitSessionAll: one row per trial, keys and columns') && ok;
t = ttFitSessionAll(Bw, 'nStarts', 1, 'dropFirst', 50, 'verbose', false); t = t.trials;
ok = check(height(t) == 300 && all(t.dropped(1:50)) && ~any(t.dropped(51:end)) && sum(t.fitted) == 250 && all(isnan(t.rl_threshold_timedMedian(1:50))) && all(isnan(t.dist_pEarly(1:50))) ...
    && all(isnan(t.reg_TR2_mix_pred(1:53))) && isfinite(t.reg_TR2_mix_pred(54)), 'ttFitSessionAll: dropFirst 50') && ok;
Da = ttSimulateDataset('nAnimals', 1, 'seed', 2, 'schedule', struct('cue', 0, 'delay', 0, 'fixed', 2, 'switching', 1, 'target', 1.8, 'switchDelays', [1.0 3.0], 'trialsPerSession', 200));
Ra = ttFitAnimalAll(Da, 'SIM01', 'ebIter', 2, 'nStarts', 1, 'verbose', false);
ok = check(numel(Ra.sessions) == 3 && height(Ra.summary) == 3 && height(Ra.trials) == 600 && all(cellfun(@(r) height(r.trials), Ra.sessions) == 200) ...
    && isequal(Ra.summary.reg_TR2_mix_settingsMode', ["crossfold" "crossfold" "self"]) && all(isfinite(Ra.trials.rl_threshold_timedMedian)), 'ttFitAnimalAll: 3 simulated sessions') && ok;
SD.TrialStartTimestamp = [0 10 20 30]; SD.RawEvents.Trial{1}.States.StopLickingPre = [0.1 0.4; 0.6 1.0]; T = ttLoadSession(SD); cn = ttCovariateNames("all");
want = [1 NaN 1 0.9 0.4 0.5 NaN NaN NaN NaN; 11 10 0 NaN NaN 8.3 NaN 1 8.5 1 / 8.5; 21 10 0 NaN NaN 18.3 NaN 0 10 0; 31 10 0 NaN NaN 9.2 NaN 0 9.2 0]; got = T{:, cellstr(cn)};
ok = check(all(ismember(cn, T.Properties.VariableNames)) && ~ismember('preCue_trialInterval', T.Properties.VariableNames) && isequal(isnan(got), isnan(want)) && max(abs(got(~isnan(want)) - want(~isnan(want)))) < 1e-9, ...
    'ttLoadSession: before-cue covariates of a Bpod SessionData') && ok;
T = ttLoadSession(struct('numTrial', 5, 'Trial', struct('firstLickTime', [0.5 NaN 0.2 1.1 NaN], 'ResponseTypeVector', [1 2 0 1 3]), 'TrialSetting', struct('DelayPeriod', [0.4 0.4 0.4 0.4 0])));
ok = check(all(ismember(cn, T.Properties.VariableNames)) && all(all(isnan(T{:, cellstr(cn)}))), 'ttLoadSession: covariate columns of a processed structure are NaN') && ok;
cv = ["preCue_stopLickTimer", "preCue_nLicks"]; bT = [0.25 -0.2]; Bc = ttRegSimulate('nTrials', 900, 'seed', 21, 'covariates', cv, 'coefCov', bT);
[~, Sm] = ttStaticRegFit({Bc}, 'model', "mix", 'covariates', cv); [~, St2] = ttStaticRegFit({Bc}, 'model', "t", 'covariates', cv); [Pd, Sd] = ttRegFitSessions({Bc}, 'model', ttRegModel("TR2_mix", 'covariates', cv), 'settings', "self");
em = Sm.coef(6:7) - bT; et = St2.coef(6:7) - bT; ed = Sd.coef(6:7) - bT;
ok = check(all(abs(em) < max(3 * Sm.coefSD(6:7), 0.05)) && all(abs(et) < 0.12) && all(abs(ed) < 0.08) && isequal(Sm.coefNames(6:7), ["stopLickTimer", "nLicks"]) && abs(Sm.wExp - 0.15) < 0.07, ...
    sprintf('covariate coefficients (true %.2f, %.2f): static mix %.3f, %.3f (SD %.3f, %.3f), static t %.3f, %.3f, dynamic %.3f, %.3f', bT, Sm.coef(6:7), Sm.coefSD(6:7), St2.coef(6:7), Sd.coef(6:7))) && ok;
rf = corr(Pd.bias, Bc.trueBias(Pd.trialNum)); rs = corr(Pd.biasSmooth, Bc.trueBias(Pd.trialNum));
ok = check(rs >= rf - 0.02 && rs > 0.8 && all(Pd.biasSmoothSD <= Pd.biasSD + 1e-9) && all(Pd.pit >= 0 & Pd.pit <= 1), sprintf('dynamic regression with covariates: bias r %.2f filtered, %.2f smoothed', rf, rs)) && ok;
Bg = arrayfun(@(i) ttRegSimulate('nTrials', 300, 'seed', 30 + i, 'session', sprintf('g%d', i), 'sessionIndex', i, 'covariates', cv, 'coefCov', bT), 1:3, 'UniformOutput', false);
[Pg, Sg, ig] = ttStaticRegFit(Bg, 'model', "mix", 'covariates', cv);
ok = check(height(Sg) == 3 && all(Sg.priorMode == "pooled") && isscalar(ig) && ismember(ig.tau, [0.003 0.01 0.03 0.1 0.3 1 3]) && all(isfinite(Sg.coefSD(:))) && height(Pg) == 3 * 297 && all(abs(ig.pool.theta(6:7)' - bT) < 0.1), ...
    sprintf('ttStaticRegFit: pooled prior on 3 sessions, tau %.3g', ig.tau)) && ok;
mc = ttModel('family', 'lnexp', 'timed', 'historyLearn', 'early', 'fixed', 'rule', 'threshold', 'covariates', cv); thc = [th; 0.3; -0.25];
Sc = ttSimulate(thc, struct('delay', delay), mc, 12, 'covariates', true); Bf = struct('tau', Sc.tau, 'R', Sc.R, 'cov', Sc.cov, 'covNames', Sc.covNames);
[thG, fG] = ttFitSession(Bf, mc, ttPrior(mc), 'nStarts', 2, 'sd', true); eb = thG(mc.iCov)' - [0.3 -0.25];
ok = check(all(abs(eb) < max(3 * fG.sd(mc.iCov)', 0.1)) && all(isfinite(fG.sd(mc.iCov))) && isequal(string(mc.names(mc.iCov)), ["b_stopLickTimer", "b_nLicks"]), ...
    sprintf('policy model with covariates: b %.3f, %.3f (true 0.30, -0.25), SD %.3f, %.3f', thG(mc.iCov), fG.sd(mc.iCov))) && ok;
m0 = ttModel('family', 'lnexp', 'timed', 'historyLearn', 'early', 'historyLearn', 'rule', 'threshold'); m2 = ttModel('family', 'lnexp', 'timed', 'historyLearn', 'early', 'historyLearn', 'rule', 'threshold', 'tieRates', false);
sp = ttRegModel("TR2_mix"); o1 = ttForward(th, struct('tau', Ssim.tau, 'R', Ssim.R), model); S0 = ttSimulate(th, struct('delay', delay), model, 11);
Ro = ttFitSessionAll(Bw, 'nStarts', 1, 'verbose', false, 'policyModels', {{'family', 'lnexp', 'timed', 'fixed', 'early', 'fixed'}}, 'policyLabels', "static", 'regModels', ["TR2_mix", "TR2_log_t"], 'staticModels', strings(0));
ok = check(string(m0.shortName) == "lnexp_ThistoryLearn_EhistoryLearn_Rthreshold" && m0.nParam == 12 && m0.nCov == 0 && ismember('alpha_down', m2.names) && sp.name == "TR2_mix" && sp.scaling == "pooled" && isempty(sp.cov) ...
    && isfinite(o1.totalLogLik) && isequal(S0.tau, Ssim.tau) && isequal(Ro.fits.branch', ["dist" "dist" "dist" "rl" "reg" "reg"]) && all(ismember(["reg_TR2_mix_pred", "rl_static_timedMedian"], Ro.trials.Properties.VariableNames)), ...
    'calls without the covariate options: names, specifications, explicit model lists') && ok;
Bq = ttRegSimulate('nTrials', 300, 'seed', 7, 'session', "wrap2", 'covariates', "preCue"); Rq = ttFitSessionAll(Bq, 'nStarts', 1, 'verbose', false); F = Rq.fits; Pq = Rq.params;
ok = check(isequal(F.branch', [repmat("dist", 1, 1), repmat("rl", 1, 4), repmat("reg", 1, 3), repmat("sreg", 1, 4)]) && all(isfinite(F.lpd30)) && sum(isfinite(F.rLog30)) == 10 && all(ismember(["sd", "label"], Pq.Properties.VariableNames)) ...
    && all(isfinite(Pq.sd(Pq.branch == "sreg" & startsWith(Pq.param, "coef_")))) && sum(Pq.label == "thresholdPreCue" & startsWith(Pq.param, "b_")) == 10 && width(Rq.density) == 13 && all(isfinite(Rq.density{:, :}(:))) ...
    && all(ismember(["rl_thresholdPreCue_covTerm", "sreg_mix_cov_pred", "reg_TR2_mix_cov_biasSmooth", "dist_pit", "preCue_nLicks"], Rq.trials.Properties.VariableNames)) && isempty(Rq.settings.skipped), ...
    'ttFitSessionAll: preset "all" with covariates') && ok;
Rn = ttFitSessionAll(rmfield(Bq, {'cov', 'covNames'}), 'models', "regression", 'verbose', false);
ok = check(isequal(sort(Rn.settings.skipped), sort(["reg TR2_mix_cov", "sreg t_cov", "sreg mix_cov"])) && isequal(Rn.fits.label', ["ln_exp", "TR2_mix", "TR2_log_t", "t", "mix"]), 'ttFitSessionAll: models with covariates left out without covariates') && ok;
Dd = ttSimulateDataset('nAnimals', 2, 'seed', 4, 'covariates', true, 'schedule', struct('cue', 0, 'delay', 0, 'fixed', 2, 'switching', 0, 'target', 1.8, 'switchDelays', [1.0 3.0], 'trialsPerSession', 200));
od = tempname; Rd = ttFitDatasetAll(Dd, od, 'models', "quick", 'verbose', false, 'nStarts', 1, 'ebIter', 2); Rd2 = ttFitDatasetAll(Dd, od, 'models', "quick", 'verbose', false);
ok = check(height(Rd.sessions) == 4 && height(Rd.trials) == 800 && isequal(unique(Rd.sessions.group)', ["A" "B"]) && all(ismember(["rl_static_b_z", "sreg_mix_coef_T1", "reg_TR2_mix_coef_bias", "group", "phase"], Rd.sessions.Properties.VariableNames)) ...
    && isempty(Rd.failed) && exist(fullfile(od, 'sessions.csv'), 'file') == 2 && exist(fullfile(od, 'trials.csv'), 'file') == 2 && isequaln(Rd2.sessions, Rd.sessions) && numel(unique(Rd.trials.session + "|" + Rd.trials.trialNum)) == 800 ...
    && all(ismember(["group", "preCue_nLicks", "reg_TR2_mix_pred"], Rd.trials.Properties.VariableNames)), 'ttFitDatasetAll: tables, group labels, files, resume') && ok;
try, rmdir(od, 's'); catch, end
cv = ["preCue_stopLickTimer", "preCue_nLicks"]; thc = {'family', 'lnexp', 'timed', 'historyLearn', 'early', 'historyLearn', 'rule', 'threshold', 'covariates', cv};
Bh = ttRegSimulate('nTrials', 600, 'seed', 11, 'session', "score1", 'covariates', cv, 'coefCov', [0.3 -0.25], 'coefT', [0.3 0.15]);
ah = {'covariates', cv, 'models', "dist", 'policyModels', {thc}, 'policyLabels', "thresholdPreCue", 'staticModels', ["mix", "mix_cov"], 'regModels', ["TR2_mix_cov", "TR2_log_t"], 'verbose', false};
Bh2 = Bh; Bh2.tau(end) = 25; Bh2.R(end) = 1 - Bh2.R(end); Bh2.cov(end, :) = 30 * Bh2.cov(end, :) + 5;
R1 = ttFitSessionAll(Bh, ah{:}); R2 = ttFitSessionAll(Bh2, ah{:}); Rn = ttFitSessionAll(Bh, ah{:}, 'scoring', "none"); Rn2 = ttFitSessionAll(Bh2, ah{:}, 'scoring', "none");
s1 = R1.split(1:599, :); s2 = R2.split(1:599, :); dd = @(c) max(abs(log(s1.(c)) - log(s2.(c)))); ex = ["dist_pred", "sreg_mix_pred", "sreg_mix_cov_pred", "reg_TR2_mix_cov_pred", "reg_TR2_log_t_pred"];
t1 = Rn.trials(Rn.trials.last30, :); t2 = Rn2.trials(Rn2.trials.last30, :); dn = @(c) max(abs(log(t1.(c)(1:end-1)) - log(t2.(c)(1:end-1)))); F1 = R1.fits(R1.fits.unit == "session", :);
ok = check(all(arrayfun(dd, ex) < 1e-9) && dd("rl_thresholdPreCue_pred") < 5e-3 && all(arrayfun(dn, ["rl_thresholdPreCue_predMedian", "sreg_mix_cov_pred", "reg_TR2_mix_cov_pred"]) > 5e-3) ...
    && all(F1.heldOut) && all(F1.scoring == "split") && all(F1.nScored30 == 180) && sum(R1.split.scored) == 180 && isequal(R1.split.scored, R1.split.trialNum > 420) && R1.settings.nFitSplit == 420, ...
    sprintf('scoring "split": predictions of earlier trials after a change of the final trial differ by %.1g (regressions, distribution) and %.1g (policy), whole-session fits by %.2g', ...
    max(arrayfun(dd, ex)), dd("rl_thresholdPreCue_pred"), dn("reg_TR2_mix_cov_pred"))) && ok;
Fn = Rn.fits(Rn.fits.unit == "session", :); tn = Rn.trials(Rn.trials.last30, :); cp = ["rl_thresholdPreCue_predMedian", "reg_TR2_mix_cov_pred", "reg_TR2_log_t_pred", "sreg_mix_pred", "sreg_mix_cov_pred"]; cl = replace(replace(cp, "predMedian", "logLik"), "_pred", "_logLik");
rw = arrayfun(@(c) corr(log(tn.(c)), log(tn.lickTime)), cp); lw = arrayfun(@(c) mean(tn.(c)), cl);
ok = check(max(abs(Fn.rLog30(2:end)' - rw)) < 1e-12 && max(abs(Fn.lpd30(2:end)' - lw)) < 1e-12 && ~any(Fn.heldOut) && isempty(Rn.split) && all(isnan(Fn.lpd30_sh)) && isequaln(R1.params, Rn.params) && isequaln(R1.trials, Rn.trials) ...
    && isequaln(R1.fits(:, 1:10), Rn.fits(:, 1:10)) && isequaln(F1.lpdAll, Fn.lpdAll) && max(abs(Fn.lpdAll - Fn.llPerTrial)) < 1e-12, 'scoring "none": scores of the whole-session fit, per-trial columns and parameters equal to "split"') && ok;
bh = {'covariates', cv, 'models', "dist", 'staticModels', ["mix", "mix_cov"], 'verbose', false}; g = @(R, c) R.fits.(c)(R.fits.unit == "session" & R.fits.branch == "sreg")';
Ra1 = ttFitSessionAll(Bh, bh{:}, 'scoring', "shuffle"); Ro = ttFitSessionAll(Bh, bh{:}, 'scoring', "shuffle", 'shuffle', "order"); Rc = ttFitSessionAll(Bh, bh{:}, 'scoring', "shuffle", 'shuffle', "covariates");
Rb = ttFitSessionAll(Bh, bh{:}, 'scoring', "both", 'nShuffle', 3); r0 = g(Ra1, "rLogAll"); ra = g(Ra1, "rLogAll_sh"); ro = g(Ro, "rLogAll_sh"); rc = g(Rc, "rLogAll_sh"); rb = g(Rb, "rLog30_sh");
ok = check(all(r0 > 0.3) && r0(2) > r0(1) + 0.03 && all(abs(ra) < 0.12) && abs(ro(1)) < 0.12 && ro(2) > ro(1) + 0.1 && abs(rc(1) - r0(1)) < 1e-9 && abs(rc(2) - r0(1)) < 0.04 && all(abs(rb) < 0.15) && all(g(Rb, "rLog30") > 0.25) ...
    && all(g(Rb, "nShuffle") == 3) && all(isnan(g(Rb, "rLogAll_sh"))) && all(g(Ra1, "lpdAll_sh") < g(Ra1, "lpdAll") - 0.1) && all(Ra1.fits.scoring == "shuffle") && ~any(Ra1.fits.heldOut), ...
    sprintf('shuffle control, rLog of static mix and mix_cov: session %.2f, %.2f, shuffle all %.2f, %.2f, order %.2f, %.2f, covariates %.2f, %.2f, both (held out) %.2f, %.2f', r0, ra, ro, rc, rb)) && ok;
Rk = ttFitAnimalAll(Da, 'SIM01', 'models', "quick", 'ebIter', 2, 'nStarts', 1, 'scoring', "both", 'verbose', false); Fk = Rk.fits(Rk.fits.unit == "session", :);
ok = check(height(Fk) == 12 && all(Fk.heldOut) && all(Fk.scoring == "both") && all(Fk.nShuffle == 1) && all(isfinite(Fk.lpd30)) && all(isfinite(Fk.lpd30_sh)) && all(isnan(Fk.lpdAll_sh)) && all(isfinite(Fk.lpdAll)) ...
    && all(ismember(["reg_TR2_mix_lpd30", "reg_TR2_mix_lpd30_sh", "sreg_mix_rLog30_sh", "rl_static_lpdAll"], Rk.summary.Properties.VariableNames)) && all(cellfun(@(r) height(r.split) == 200, Rk.sessions)) ...
    && Rk.settings.scoring == "both" && all(Ra.fits.scoring == "split") && all(Rd.fits.scoring == "split") && all(Rd.fits.heldOut(Rd.fits.unit == "session")), 'ttFitAnimalAll: scoring "both", score columns and summary') && ok;
oc = tempname; mkdir(fullfile(oc, 'data')); Rc = cell(3, 1);
for k = 1:3
    Bk = ttRegSimulate('nTrials', 150, 'seed', 20 + k); trials = table(Bk.trialNum, Bk.tau, Bk.R == 1, Bk.delay, 'VariableNames', {'trialNum', 'lickTime', 'rewarded', 'delay'});
    fk = fullfile(oc, 'data', "col_s" + k + ".mat"); save(fk, 'trials'); sub = fullfile(oc, 'fits'); if k == 3, sub = fullfile(oc, 'fits', 'more'); end
    Rc{k} = ttFitSessionAll(fk, 'animal', "COL", 'models', "dist", 'staticModels', "mix", 'scoring', "none", 'outDir', sub, 'verbose', false);
end
Cf = ttCollectFits(fullfile(oc, 'fits'), 'write', true); Cc = ttCollectFits(Rc); C1 = ttCollectFits(fullfile(oc, 'fits'), 'recursive', false); msg = "";
copyfile(fullfile(oc, 'fits', 'col_s1_fits.mat'), fullfile(oc, 'fits', 'more', 'col_s1_fits.mat')); try, ttCollectFits(fullfile(oc, 'fits')); catch err, msg = string(err.identifier) + " " + string(err.message); end
ok = check(isequal(Cf.sessions.session, "col_s" + (1:3)') && all(Cf.sessions.animal == "COL") && isequal(Cf.sessions.nFitted, [150; 150; 150]) && height(Cf.trials) == 450 && height(unique(Cf.trials(:, {'session', 'trialNum'}))) == 450 ...
    && isequaln(Cf.trials, Cc.trials) && isequaln(Cf.params, Cc.params) && isequaln(Cf.fits, Cc.fits) && numel(Cf.files) == 3 && isempty(Cc.files) && height(C1.sessions) == 2 && ismember('sreg_mix_coef_T1', Cf.sessions.Properties.VariableNames) ...
    && abs(Cf.sessions.sreg_mix_coef_T1(2) - Rc{2}.params.value(Rc{2}.params.branch == "sreg" & Rc{2}.params.param == "coef_T1")) < 1e-12 && all(isfile(fullfile(oc, 'fits', ["sessions.csv", "trials.csv", "fits.csv", "params.csv"]))) ...
    && startsWith(msg, "ttCollectFits:duplicateSession") && contains(msg, "col_s1_fits.mat") && contains(msg, "more"), 'ttCollectFits: tables over sessions from a folder and from a cell array, csv files, duplicate session error') && ok;
try, rmdir(oc, 's'); catch, end
Cw = ttCollectFits(Ra.sessions); [m1, n1] = wideMismatch(Cw.sessions, Ra.fits); [m2, n2] = wideMismatch(Ra.summary, Ra.fits); [m3, n3] = wideMismatch(Rd.sessions, Rd.fits);
scn = ["llPerTrial", "mae30", "r30", "rLog30", "lpd30", "maeAll", "rLogAll", "lpdAll", "ll", "mae", "rLog", "ll30"]; Fr = Ra.fits(Ra.fits.unit == "session" & ismember(Ra.fits.branch, ["reg", "sreg"]), :);
ok = check(m1 == 0 && m2 == 0 && m3 == 0 && n1 > 100 && n2 == n1 && n3 > 100 && ~any(ismember(Ra.params.param(ismember(Ra.params.branch, ["reg", "sreg"])), scn)) && ~any(ismember(Rd.params.param(ismember(Rd.params.branch, ["reg", "sreg"])), scn)) && all(Ra.fits.scoring == "split") && all(Rd.fits.scoring == "split") ...
    && max(abs(Fr.rLog30 - Fr.rLogAll)) > 1e-6, sprintf('wide score columns equal R.fits with scoring "split": %d, %d and %d values compared', n1, n2, n3)) && ok;
% value and rpe columns: definitions per signal and rule, NaN for models without a per-trial error
bp = {'family', 'lnexp', 'timed', 'historyLearn', 'early', 'fixed'}; Bp = ttRegSimulate('nTrials', 200, 'seed', 31); Rb01 = double(Bp.R(:));
Vp = {[bp, {'signal', 'rate', 'rule', 'pg'}], [bp, {'signal', 'td', 'rule', 'pg'}], [bp, {'rule', 'stepq'}], [bp, {'rule', 'threshold'}], {'family', 'lnexp', 'timed', 'history', 'early', 'fixed'}};
Rp = ttFitSessionAll(Bp, 'models', "rl", 'policyModels', Vp, 'policyLabels', ["rewardRate", "critic", "stepValue", "threshold", "history"], 'nStarts', 1, 'scoring', "none", 'verbose', false);
tp = Rp.trials(Rp.trials.fitted, :); rr = Rb01(1:height(tp));
ok = check(max(abs(tp.rl_rewardRate_rpe - tp.rl_rewardRate_delta)) < 1e-12 && max(abs(tp.rl_rewardRate_value - tp.rl_rewardRate_rho)) < 1e-12 && max(abs(tp.rl_rewardRate_rpe - 0.98 * (rr - tp.rl_rewardRate_value))) < 1e-12 ...
    && max(abs(tp.rl_critic_rpe - tp.rl_critic_delta)) < 1e-12 && all(isfinite(tp.rl_critic_value)) && max(abs(tp.rl_stepValue_rpe - (rr - tp.rl_stepValue_value))) < 1e-12 && all(tp.rl_stepValue_value > 0 & tp.rl_stepValue_value < 1) ...
    && all(isnan(tp.rl_threshold_rpe)) && all(isnan(tp.rl_threshold_value)) && all(isnan(tp.rl_history_rpe)) && all(isnan(tp.rl_history_value)), 'value and rpe columns of the policy models: reward rate, critic, step-shaped action value, NaN for threshold and history') && ok;
if ok, fprintf('run_tests: all passed\n'); else, fprintf('run_tests: FAILURES\n'); end
end
function ok = check(cond, name)
ok = logical(cond); if ok, fprintf('  pass  %s\n', name); else, fprintf('  FAIL  %s\n', name); end
end

function [nBad, nAll] = wideMismatch(W, F)
% number of score columns of a wide table (one row per session) that differ from R.fits, and number compared
sc = ["llPerTrial", "mae30", "r30", "rLog30", "lpd30", "maeAll", "rLogAll", "lpdAll"]; F = F(F.unit == "session", :); nBad = 0; nAll = 0;
for i = 1:height(F)
    L = F.branch(i) + "_" + F.label(i) + "_"; if F.branch(i) == "dist", L = "dist_"; end, w = W(W.session == F.session(i), :);
    for s = sc, c = matlab.lang.makeValidName(L + s); nAll = nAll + 1; if height(w) ~= 1 || ~ismember(c, W.Properties.VariableNames) || ~isequaln(w.(c), F.(s)(i)), nBad = nBad + 1; end, end
end
end
