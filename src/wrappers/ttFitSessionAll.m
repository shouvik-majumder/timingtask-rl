function R = ttFitSessionAll(in, varargin)
%TTFITSESSIONALL  Fit one session with the lick-time distribution, the policy models and the dynamic regressions, and collect the results per trial.
%
%   R = ttFitSessionAll(file)
%   R = ttFitSessionAll(T)
%   R = ttFitSessionAll(B, 'outDir', d, 'dropFirst', 50, 'plot', true)
%   R = ttFitSessionAll(in, 'policyModels', V, 'policyLabels', L, 'regModels', ["TR2_mix", "TR2_log_t"], 'distFamily', 'ln_exp', ...
%                       'minBlock', 80, 'nStarts', 3, 'animal', 'RD50', 'session', 'RD50_250221_155134', 'verbose', true)
%
%   Input (in)
%     file       path of a processed session file (variable S) or a Bpod session file (variable
%                SessionData), read by ttLoadSession
%     T          trial table with the columns of ttLoadSession (lickTime required, and trialNum,
%                outcome, rewarded, delay, cued filled in when absent)
%     B          processed structure S, Bpod SessionData, or a session structure with fields tau
%                (s), R (0/1) and optionally delay (s), trialNum, session (ttSessionBlocks,
%                ttRegSimulate, ttSimulate)
%   Options
%     'dropFirst'     number of trials removed from the start of the session before fitting, counted
%                     over all trials in trialNum order (cued or not). Default 0.
%     'distFamily'    ttDistFamilies name. Default 'ln_exp' (log-normal + exponential mixture).
%     'minBlock'      fewest trials of a delay block fitted on its own. Default 80.
%     'policyModels'  cell array of ttModel argument lists (ttModelSet format). Default:
%                       static           {'family','lnexp','timed','fixed','early','fixed'}
%                                        lnexp_Tfixed_Efixed
%                       policyGradient   {'family','lnexp','timed','historyLearn','early','fixed','signal','rate','rule','pg'}
%                                        lnexp_ThistoryLearn_Efixed
%                       threshold        {'family','lnexp','timed','historyLearn','early','historyLearn','rule','threshold'}
%                                        lnexp_ThistoryLearn_EhistoryLearn_Rthreshold
%     'policyLabels'  labels used in the column names, one per policy model. Default: the labels
%                     above for the default models, model.shortName otherwise.
%     'regModels'     ttRegModel names or specifications. Default ["TR2_mix", "TR2_log_t"].
%     'nStarts'       starts of the MAP fit of each policy model (ttFitSession). Default 3.
%     'animal', 'session'   names written to the tables (default: from the input)
%     'outDir'        when given, R is saved to <outDir>/<session>_fits.mat, the trial table to
%                     <session>_trials.csv and, with 'plot', the figures to <session>_<branch>.png
%     'plot'          ttPlotSessionFit figures. Default false.
%
%   Fitted trials: cued trials (ttLoadSession) after the dropped ones.
%   Distribution: the family is fitted by maximum likelihood to the lick times of the fitted trials,
%   and to every delay block (delay rounded to 0.05 s) with at least minBlock trials when the
%   session has more than one delay level. Per trial, the posterior probability of the early
%   (exponential) component under the session fit and under the block fit.
%   Policy models: MAP fit under the default prior ttPrior (ttFitSession), then ttForward with the
%   fitted parameters for the per-trial latent variables.
%   Regressions: ttRegFitSessions with 'settings' "self" (settings fitted on the session itself,
%   predictions from earlier trials only given the settings).
%
%   R.trials   one row per trial of the session, keyed by session and trialNum:
%     session, animal, trialNum (ttLoadSession: Bpod trial number for a Bpod file, position in the
%     processed arrays for a processed file), bpodTrial (Bpod trial number), lickTime (s), outcome,
%     rewarded, delay (s), cued, noCue, dropped, fitted, fitIndex (position among the fitted trials),
%     last30 (fitted trial in the last 30 % of the fitted trials)
%     dist_pEarly        P(early component | lick time), session fit
%     dist_pEarlyBlock   the same under the fit of the trial's delay block (NaN outside a block)
%     dist_logLik        log density of the lick time under the session fit (log 1/s)
%     dist_blockDelay    delay level of the trial's block (s)
%     rl_<label>_timedMedian  median of the timed component, exp(u_z) (s)
%     rl_<label>_uz           timed location u_z, history terms included (log s)
%     rl_<label>_step         move of the timed intercept after the trial (log s)
%     rl_<label>_delta        learning signal of the trial (r - rho for signal 'rate')
%     rl_<label>_rho          reward rate before the trial
%     rl_<label>_resp         P(early component | lick time) under the policy
%     rl_<label>_predMedian   median of the policy (s)
%     rl_<label>_surprise     log lick time - mean of log lick time under the policy (log s)
%     rl_<label>_est          timed intercept before the trial minus the margin m_z when the model
%                             has one (the delay estimate of the threshold rule, log s)
%     rl_<label>_piEarly      weight of the early component on the trial
%     rl_<label>_logLik       log density of the lick time (log 1/s)
%     reg_<label>_pred        median of the predictive distribution from earlier trials (s)
%     reg_<label>_bias        bias term before the trial as a lick time, exp(bias) for log-scale
%                             models (s): the median of timed licks at average trial history
%     reg_<label>_biasLog     bias term (log s)
%     reg_<label>_biasStep    change of the bias term after the trial (fitting scale)
%     reg_<label>_err         log lick time - log pred
%     reg_<label>_qExp        P(exponential component | lick time)
%     reg_<label>_w           weight of the exponential component before the trial
%     reg_<label>_logLik      log predictive density of the lick time (log 1/s)
%     Trials that are not fitted have NaN in every model column. Regression columns start at the
%     fourth fitted trial (the first design row).
%   R.fits     one row per fit: session, branch ("dist", "rl", "reg"), model, label, unit ("session"
%              or the delay block), nTrials, nParam, logLik (sum over the fitted trials of the
%              branch), llPerTrial, BIC, mae30 (median absolute error of the predicted median, s) and
%              r30 (correlation of predicted and observed lick time) on the last 30 % of the fitted
%              trials, nScored30. The parameters are fitted on all fitted trials, so these scores are
%              in sample for the policy models and the distribution.
%   R.params   one row per fitted quantity: session, branch, model, unit, param, value (policy
%              parameters and exitflag, distribution summaries of ttDistFamilies, regression settings
%              and the scores of ttRegFitSessions)
%   R.dist     family, units (one row per fit), params, curves (fitted densities on a grid)
%   R.rl       per policy model: label, shortName, description, names, theta, prior, exitflag
%   R.reg      per regression: label, name, S (ttRegFitSessions session row), settings
%   R.settings source, animal, session, dropFirst, trial counts, model lists and options
p = inputParser;
p.addParameter('outDir', '', @(x) ischar(x) || isstring(x)); p.addParameter('dropFirst', 0, @(x) isnumeric(x) && x >= 0);
p.addParameter('policyModels', {}, @iscell); p.addParameter('policyLabels', strings(0), @(x) isstring(x) || iscellstr(x));
p.addParameter('regModels', ["TR2_mix", "TR2_log_t"], @(x) isstring(x) || iscellstr(x) || isstruct(x)); p.addParameter('distFamily', 'ln_exp', @ischar);
p.addParameter('minBlock', 80, @isnumeric); p.addParameter('nStarts', 3, @isnumeric); p.addParameter('plot', false, @islogical);
p.addParameter('animal', '', @(x) ischar(x) || isstring(x)); p.addParameter('session', '', @(x) ischar(x) || isstring(x)); p.addParameter('verbose', true, @islogical);
p.parse(varargin{:}); o = p.Results;
[V, labels, regs] = wrapDefaults(o.policyModels, o.policyLabels, o.regModels);
[T, source] = wrapInput(in, o.animal, o.session); n = height(T); ses = T.session(1); tic;
dropped = (1:n)' <= o.dropFirst; fit = T.cued & ~dropped; q = T(fit, :);
if height(q) < 30, error('ttFitSessionAll:trials', 'session %s has %d fitted trials', ses, height(q)); end
B = struct('tau', q.lickTime, 'R', double(q.rewarded), 'delay', q.delay, 'trialNum', q.trialNum, 'session', char(ses), 'sessionIndex', 1, 'phase', '', 'animal', char(T.animal(1)));
if o.verbose, fprintf('ttFitSessionAll %s: %d trials, %d fitted\n', ses, n, height(q)); end
Z = wrapDist(q.lickTime, q.delay, o.distFamily, o.minBlock);
rl = struct('label', {}, 'model', {}, 'theta', {}, 'fit', {}, 'prior', {}, 'cols', {});
for k = 1:numel(V)
    model = ttModel(V{k}{:}); [theta, fitk] = ttFitSession(B, model, ttPrior(model), 'nStarts', o.nStarts);
    rl(k) = struct('label', labels(k), 'model', model, 'theta', theta, 'fit', fitk, 'prior', "ttPrior default", 'cols', wrapRL(theta, B, model));
    if o.verbose, fprintf('  policy %s: log-likelihood per trial %.3f\n', model.shortName, fitk.logLik / height(q)); end
end
reg = struct('label', {}, 'spec', {}, 'S', {}, 'settings', {}, 'cols', {});
for k = 1:numel(regs)
    [P, S, st] = ttRegFitSessions({B}, 'model', regs(k), 'settings', "self");
    reg(k) = struct('label', regs(k).name, 'spec', regs(k), 'S', S, 'settings', st, 'cols', wrapReg(P, regs(k)));
    if o.verbose, fprintf('  regression %s: log predictive density per trial %.3f\n', regs(k).name, S.ll); end
end
settings = struct('source', source, 'animal', T.animal(1), 'session', ses, 'dropFirst', o.dropFirst, 'nTrials', n, 'nCued', sum(T.cued), 'nFitted', height(q), ...
    'distFamily', string(o.distFamily), 'minBlock', o.minBlock, 'policyModels', {V}, 'policyLabels', labels, 'policyShortNames', string(arrayfun(@(r) r.model.shortName, rl, 'UniformOutput', false)), ...
    'prior', "ttPrior default", 'nStarts', o.nStarts, 'regModels', [regs.name], 'regSettings', "self", 'runtime_s', NaN, 'created', string(datetime('now')), 'matlab', string(version));
R = wrapSession(T, dropped, Z, rl, reg, settings); R.settings.runtime_s = toc;
if o.outDir ~= "", wrapSave(R, char(o.outDir)); end
if o.plot, ttPlotSessionFit(R, 'outDir', char(o.outDir)); end
if o.verbose, fprintf('ttFitSessionAll %s done in %.0f s\n', ses, R.settings.runtime_s); end
end
