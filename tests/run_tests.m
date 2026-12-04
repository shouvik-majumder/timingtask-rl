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
ok = check(height(t) == 300 && isequal(t.trialNum, (1:300)') && numel(unique(t.session + "|" + t.trialNum)) == 300 && all(ismember(cols, t.Properties.VariableNames)) && height(F) == 8 ...
    && isnan(t.rl_threshold_timedMedian(10)) && all(isfinite(t.rl_threshold_timedMedian(t.fitted))) && sum(isfinite(t.reg_TR2_mix_pred)) == 296, 'ttFitSessionAll: one row per trial, keys and columns') && ok;
t = ttFitSessionAll(Bw, 'nStarts', 1, 'dropFirst', 50, 'verbose', false); t = t.trials;
ok = check(height(t) == 300 && all(t.dropped(1:50)) && ~any(t.dropped(51:end)) && sum(t.fitted) == 250 && all(isnan(t.rl_threshold_timedMedian(1:50))) && all(isnan(t.dist_pEarly(1:50))) ...
    && all(isnan(t.reg_TR2_mix_pred(1:53))) && isfinite(t.reg_TR2_mix_pred(54)), 'ttFitSessionAll: dropFirst 50') && ok;
Da = ttSimulateDataset('nAnimals', 1, 'seed', 2, 'schedule', struct('cue', 0, 'delay', 0, 'fixed', 2, 'switching', 1, 'target', 1.8, 'switchDelays', [1.0 3.0], 'trialsPerSession', 200));
Ra = ttFitAnimalAll(Da, 'SIM01', 'ebIter', 2, 'nStarts', 1, 'verbose', false);
ok = check(numel(Ra.sessions) == 3 && height(Ra.summary) == 3 && height(Ra.trials) == 600 && all(cellfun(@(r) height(r.trials), Ra.sessions) == 200) ...
    && isequal(Ra.summary.reg_TR2_mix_settingsMode', ["crossfold" "crossfold" "self"]) && all(isfinite(Ra.trials.rl_threshold_timedMedian)), 'ttFitAnimalAll: 3 simulated sessions') && ok;
if ok, fprintf('run_tests: all passed\n'); else, fprintf('run_tests: FAILURES\n'); end
end
function ok = check(cond, name)
ok = logical(cond); if ok, fprintf('  pass  %s\n', name); else, fprintf('  FAIL  %s\n', name); end
end
