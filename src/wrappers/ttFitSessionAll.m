function R = ttFitSessionAll(in, varargin)
%TTFITSESSIONALL  Fit one session with the lick-time distribution, the policy models and the static and dynamic regressions, and collect the results per trial.
%
%   R = ttFitSessionAll(file)
%   R = ttFitSessionAll(T)
%   R = ttFitSessionAll(B, 'models', "quick", 'outDir', d, 'dropFirst', 50, 'plot', true)
%   R = ttFitSessionAll(in, 'scoring', "both", 'shuffle', "all", 'nShuffle', 1, 'shuffleSeed', 1)
%   R = ttFitSessionAll(in, 'policyModels', V, 'policyLabels', L, 'regModels', ["TR2_mix", "TR2_log_t"], 'staticModels', ["t", "mix"], ...
%                       'covariates', "preCue", 'policyCovariates', "preCue7", 'distFamily', 'ln_exp', 'minBlock', 80, 'nStarts', 3, ...
%                       'animal', 'M01', 'session', 'M01_250221_155134', 'verbose', true)
%
%   Input (in)
%     file       path of a processed session file (variable S) or a Bpod session file (variable
%                SessionData), read by ttLoadSession, or of a file holding a trial table T (a .mat
%                file with a table variable, or a .csv file). A table without the column session
%                takes the file name as session.
%     T          trial table with the columns of ttLoadSession (lickTime required, and trialNum,
%                outcome, rewarded, delay, cued filled in when absent)
%     B          processed structure S, Bpod SessionData, or a session structure with fields tau
%                (s), R (0/1) and optionally delay (s), trialNum, session, cov, covNames
%                (ttSessionBlocks, ttRegSimulate, ttSimulate)
%   Options
%     'models'        preset or list of presets. Default "all".
%                       "all"         policy models static, policyGradient, threshold, thresholdPreCue,
%                                     static regressions t, mix, t_cov, mix_cov, dynamic regressions
%                                     TR2_mix, TR2_mix_cov, TR2_log_t
%                       "quick"       policy model static, static regression mix, dynamic regression
%                                     TR2_mix
%                       "rl"          the policy models of "all"
%                       "regression"  the static and dynamic regressions of "all"
%                       "dist"        the lick-time distribution alone
%                     The lick-time distribution is fitted with every preset.
%     'policyModels'  cell array of ttModel argument lists (ttModelSet format), replaces the policy
%                     models of the preset. Models of the presets:
%                       static           {'family','lnexp','timed','fixed','early','fixed'}
%                       policyGradient   {'family','lnexp','timed','historyLearn','early','fixed','signal','rate','rule','pg'}
%                       threshold        {'family','lnexp','timed','historyLearn','early','historyLearn','rule','threshold'}
%                       thresholdPreCue  threshold with 'covariates', policyCovariates
%     'policyLabels'  labels used in the column names, one per policy model of 'policyModels'.
%                     Default: model.shortName.
%     'regModels'     ttRegModel names or specifications, replaces the dynamic regressions of the
%                     preset. A name with the suffix "_cov" carries the covariates.
%     'staticModels'  static regressions (ttStaticRegFit), replaces those of the preset: "t" (Student
%                     t), "mix" (log-normal + exponential), "t_cov", "mix_cov" (with covariates)
%     'covariates'    covariate columns of the regressions with covariates (set name of
%                     ttCovariateNames or column names). Default "preCue".
%     'policyCovariates'  covariate columns of thresholdPreCue. Default "preCue7".
%     'staticFitRows' 'fitRows' of ttStaticRegFit for the whole-session fit: "all" (default) or
%                     "first70"
%     'scoring'       origin of the single-trial scores of R.fits (see Scoring). Default "split".
%                       "split"    every model is fitted a second time on the first 70 % of the
%                                  fitted trials and scored on the last 30 %
%                       "shuffle"  shuffle control. Every model is also fitted to shuffled copies
%                                  of the session. The scores of the whole-session fit on all
%                                  fitted trials are given for the session and for the copies.
%                       "both"     the scores of "split" for the session and for shuffled copies,
%                                  each copy fitted on its first 70 % and scored on its last 30 %
%                       "none"     no second fit. Scores of the whole-session fit on the last 30 %
%                                  of its own fitted trials.
%     'shuffle'       "all" (default), "order" or "covariates" (see Scoring)
%     'nShuffle'      number of shuffled copies fitted in the modes "shuffle" and "both". Default 1.
%     'shuffleSeed'   seed of the permutations. Copy c uses shuffleSeed + c - 1. Default 1.
%     'dropFirst'     number of trials removed from the start of the session before fitting, counted
%                     over all trials in trialNum order (cued or not). Default 0.
%     'distFamily'    ttDistFamilies name. Default 'ln_exp' (log-normal + exponential mixture).
%     'minBlock'      fewest trials of a delay block fitted on its own. Default 80.
%     'nStarts'       starts of the MAP fit of each policy model (ttFitSession). Default 3.
%     'animal', 'session'   names written to the tables (default: from the input)
%     'outDir'        when given, R is saved to <outDir>/<session>_fits.mat, the trial table to
%                     <session>_trials.csv and, with 'plot', the figures to <session>_<figure>.png
%                     with the figure names overview, density, prediction, scores, pit, coef
%                     (ttCollectFits reads the saved results of many sessions into one set of tables)
%     'plot'          ttPlotSessionFit figures. Default false.
%
%   Fitted trials: cued trials (ttLoadSession) after the dropped ones.
%   Covariates: the columns preCue_<name> of the input (ttLoadSession on a Bpod file). A column is
%   available when it has at least 10 finite values on the fitted trials that are not all equal. A
%   model with covariates uses the available columns of its list and is left out, with a message,
%   when none is available (R.settings.skipped).
%   Distribution: the family is fitted by maximum likelihood to the lick times of the fitted trials,
%   and to every delay block (delay rounded to 0.05 s) with at least minBlock trials when the
%   session has more than one delay level. Per trial, the posterior probability of the early
%   (exponential) component under the session fit and under the block fit.
%   Policy models: MAP fit under the default prior ttPrior (ttFitSession), then ttForward with the
%   fitted parameters for the per-trial latent variables. A model with covariate terms has a first
%   start at the fit of the same model without them, with the covariate coefficients at 0, when that
%   model is in the list. Parameter SD: ttPosteriorSD.
%   Static regressions: ttStaticRegFit on the session with the prior of a single session ('single'
%   "weak").
%   Dynamic regressions: ttRegFitSessions with 'settings' "self" (settings fitted on the session
%   itself, predictions from earlier trials only given the settings).
%
%   Scoring. Scores of a model on a set of trials: mae (median absolute error of the predicted
%   median, s), r and rLog (correlation of predicted median and lick time, and of their logs), lpd
%   (mean log density of the lick time, log 1/s).
%   Fit on the first 70 % ("split", "both"). The fitting trials are the first nFit = max(23,
%   round(0.7 n)) of the n fitted trials. The scored trials are the fitted trials after the first
%   round(0.7 n) that are no fitting trials. Distribution: the family is fitted to the fitting
%   trials. Policy models: one MAP fit under the same prior with the log-likelihood summed over the
%   fitting trials, started at the whole-session parameters and then at the nStarts starts of
%   ttFitSession. Static regressions: ttStaticRegFit 'fitRows' "first70". Dynamic regressions:
%   settings fitted on the fitting trials (ttRegFitSessions 'fitTrials' "first70"). Covariates and
%   regressors are centred on means over the fitting trials. The prediction of a scored trial uses
%   these parameters and the latent variables of the model run forward through the earlier trials
%   with their observed lick times and outcomes.
%   Shuffled copies ("shuffle", "both"). 'shuffle' "all": the trials are permuted (lick time,
%   outcome and delay of a trial stay together) and the covariate rows are permuted by a second,
%   independent permutation. This removes the relation of a lick time to earlier trials and to the
%   covariates of its own trial. "order": the trials are permuted together with their covariates,
%   which removes the relation to earlier trials. "covariates": the covariate rows alone are
%   permuted, which removes the relation to the covariates. The marginal distributions of lick
%   time, outcome and covariates over the fitted trials are unchanged. Every model is fitted to
%   each copy by the procedure applied to the session (a fit of a copy on its first 70 % uses the
%   nStarts starts of ttFitSession).
%   The per-trial columns, R.params, R.density and the log-likelihood columns of R.fits come from
%   the whole-session fit of the session in every mode.
%
%   R.trials   one row per trial of the session, keyed by session, trialNum and bpodTrial:
%     session, animal, trialNum (ttLoadSession: Bpod trial number for a Bpod file, position in the
%     processed arrays for a processed file), bpodTrial (Bpod trial number), lickTime (s), outcome,
%     rewarded, delay (s), cued, noCue, dropped, fitted, fitIndex (position among the fitted trials),
%     last30 (fitted trial in the last 30 % of the fitted trials), preCue_<name> (covariates, units
%     in ttLoadSession)
%     dist_pEarly        P(early component | lick time), session fit
%     dist_pEarlyBlock   the same under the fit of the trial's delay block (NaN outside a block)
%     dist_logLik        log density of the lick time under the session fit (log 1/s)
%     dist_blockDelay    delay level of the trial's block (s)
%     dist_pit           CDF of the session fit at the lick time
%     rl_<label>_timedMedian  median of the timed component, exp(u_z) (s)
%     rl_<label>_uz           timed location u_z, history and covariate terms included (log s)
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
%     rl_<label>_pit          policy CDF at the lick time
%     rl_<label>_covTerm      covariate term of the timed location (log s, 0 without covariates)
%     sreg_<label>_pred       median of the fitted distribution of the trial (s)
%     sreg_<label>_mu         location x' theta (log s)
%     sreg_<label>_err        log lick time - log pred
%     sreg_<label>_qExp       P(exponential component | lick time)
%     sreg_<label>_logLik     log density of the lick time (log 1/s)
%     sreg_<label>_pit        CDF at the lick time
%     reg_<label>_pred        median of the predictive distribution from earlier trials (s)
%     reg_<label>_bias        bias term before the trial as a lick time, exp(bias) for log-scale
%                             models (s): the median of timed licks at average trial history
%     reg_<label>_biasLog     bias term (log s)
%     reg_<label>_biasStep    change of the bias term after the trial (fitting scale)
%     reg_<label>_err         log lick time - log pred
%     reg_<label>_qExp        P(exponential component | lick time)
%     reg_<label>_w           weight of the exponential component before the trial
%     reg_<label>_logLik      log predictive density of the lick time (log 1/s)
%     reg_<label>_biasSD      posterior SD of the bias term before the trial (fitting scale)
%     reg_<label>_biasSmooth  bias term given all trials of the session, as a lick time (s)
%     reg_<label>_biasSmoothLog, reg_<label>_biasSmoothSD   the same on the fitting scale, and its SD
%     reg_<label>_pit         predictive CDF at the lick time
%     Trials that are not fitted have NaN in every model column. Regression columns start at the
%     fourth fitted trial (the first design row).
%   R.fits     one row per fit: session, branch ("dist", "rl", "sreg", "reg"), model, label, unit
%              ("session" or the delay block), nTrials, nParam, logLik (sum over the fitted trials of
%              the branch), llPerTrial, BIC, and for the unit "session" the scores
%                mae30, r30, rLog30, lpd30, nScored30  on the last 30 % of the fitted trials: from
%                    the fit on the first 70 % for "split" and "both" (heldOut true), from the
%                    whole-session fit for "none" and "shuffle" (heldOut false). In the second
%                    case the dynamic regressions predict every trial from the earlier trials
%                    given settings fitted on the whole session, and the other branches score
%                    trials that entered their fit.
%                maeAll, rLogAll, lpdAll, nScoredAll   of the whole-session fit on all fitted trials
%                mae30_sh, r30_sh, rLog30_sh, lpd30_sh, maeAll_sh, rLogAll_sh, lpdAll_sh  the same
%                    scores of the shuffled copies, mean over the copies. "shuffle": whole-session
%                    fits of the copies. "both": fits of the copies on their first 70 %, the
%                    columns with All are NaN. NaN without copies.
%                heldOut, scoring (mode), nShuffle
%   R.params   one row per fitted quantity: session, branch, model, unit, param, value, sd, label.
%              Policy parameters with the posterior SD and exitflag, distribution summaries of
%              ttDistFamilies, regression settings, and the regression coefficients coef_<name>
%              with their SD (dynamic: filtered coefficients after the last trial). Scores are
%              rows of R.fits only. The scores computed by ttRegFitSessions and ttStaticRegFit
%              for the whole-session fit are in R.reg(k).S and R.sreg(k).S.
%   R.split    for "split" and "both", one row per fitted trial: session, trialNum, lickTime (s), inFit
%              (fitting trial), scored, and per model <branch>_<label>_pred (predicted median under
%              the fit on the first 70 %, s) and <branch>_<label>_logLik (log 1/s), with dist_pred
%              and dist_logLik for the distribution. An empty table otherwise.
%   R.density  table: x (s), and per model the mean over the fitted trials of the fitted or
%              predictive density (1/s): dist, rl_<label>, sreg_<label>, reg_<label>
%   R.dist     family, units (one row per fit), params, curves (fitted densities on a grid)
%   R.rl       per policy model: label, shortName, description, names, theta, sd, prior, exitflag
%   R.sreg     per static regression: label, name, S (ttStaticRegFit session row), info
%   R.reg      per dynamic regression: label, name, S (ttRegFitSessions session row), settings
%   R.settings source, animal, session, dropFirst, trial counts, model lists, covariates, skipped
%              models, options, scoring, shuffle, nShuffle (number of shuffled copies fitted, 0
%              in the modes "split" and "none"), shuffleSeed, nFitSplit (nFit)
p = inputParser;
p.addParameter('outDir', '', @(x) ischar(x) || isstring(x)); p.addParameter('dropFirst', 0, @(x) isnumeric(x) && x >= 0);
p.addParameter('models', "all", @(x) ischar(x) || isstring(x) || iscellstr(x));
p.addParameter('policyModels', {}, @iscell); p.addParameter('policyLabels', strings(0), @(x) isstring(x) || iscellstr(x));
p.addParameter('regModels', strings(0), @(x) isstring(x) || iscellstr(x) || isstruct(x)); p.addParameter('staticModels', strings(0), @(x) isstring(x) || iscellstr(x));
p.addParameter('covariates', "preCue", @(x) ischar(x) || isstring(x) || iscellstr(x)); p.addParameter('policyCovariates', "preCue7", @(x) ischar(x) || isstring(x) || iscellstr(x));
p.addParameter('staticFitRows', "all", @(x) ismember(string(x), ["all", "first70"])); p.addParameter('distFamily', 'ln_exp', @ischar);
p.addParameter('minBlock', 80, @isnumeric); p.addParameter('nStarts', 3, @isnumeric); p.addParameter('plot', false, @islogical);
p.addParameter('animal', '', @(x) ischar(x) || isstring(x)); p.addParameter('session', '', @(x) ischar(x) || isstring(x)); p.addParameter('verbose', true, @islogical);
p.addParameter('scoring', "split", @(x) ismember(lower(string(x)), ["split", "shuffle", "both", "none"])); p.addParameter('shuffle', "all", @(x) ismember(lower(string(x)), ["all", "order", "covariates"]));
p.addParameter('nShuffle', 1, @(x) isnumeric(x) && x >= 0); p.addParameter('shuffleSeed', 1, @isnumeric);
p.parse(varargin{:}); o = p.Results; given = setdiff(p.Parameters, p.UsingDefaults);
[T, source] = wrapInput(in, o.animal, o.session); n = height(T); ses = T.session(1); tic;
dropped = (1:n)' <= o.dropFirst; fit = T.cued & ~dropped; q = T(fit, :);
if height(q) < 30, error('ttFitSessionAll:trials', 'session %s has %d fitted trials', ses, height(q)); end
B = wrapBlock(q, ses, 1, '', T.animal(1)); covAvail = wrapCovAvail(q); M = wrapDefaults(o, given, covAvail);
if o.verbose, fprintf('ttFitSessionAll %s: %d trials, %d fitted\n', ses, n, height(q)); for s = M.notes, fprintf('  %s\n', s); end, end
F0 = wrapFitBlock(B, q, M, o, [], [], true, o.verbose); rl = F0.rl;
regNames = strings(1, 0); if ~isempty(M.regs), regNames = [M.regs.name]; end
settings = struct('source', source, 'animal', T.animal(1), 'session', ses, 'dropFirst', o.dropFirst, 'nTrials', n, 'nCued', sum(T.cued), 'nFitted', height(q), ...
    'distFamily', string(o.distFamily), 'minBlock', o.minBlock, 'models', string(o.models), 'policyModels', {M.V}, 'policyLabels', M.labels, 'policyShortNames', string(arrayfun(@(r) r.model.shortName, rl, 'UniformOutput', false)), ...
    'prior', "ttPrior default", 'nStarts', o.nStarts, 'regModels', regNames, 'regSettings', "self", 'staticModels', [M.sregs.name], 'staticFitRows', string(o.staticFitRows), ...
    'covariatesAvailable', covAvail, 'skipped', M.skipped, 'runtime_s', NaN, 'created', string(datetime('now')), 'matlab', string(version));
if isempty(M.sregs), settings.staticModels = strings(1, 0); end
R = wrapSession(T, dropped, F0.Z, F0.rl, F0.reg, F0.sreg, settings);
% scores: fit on the first 70 % and shuffled copies
mode = lower(string(o.scoring)); shf = lower(string(o.shuffle)); nF = height(q); nFit = wrapNFit(nF); Sw = wrapScores(F0, q.trialNum, q.lickTime); Ss = []; Sh = []; Pt = [];
if ismember(mode, ["split", "both"])
    if o.verbose, fprintf('  scoring: every model fitted on the first %d of the %d fitted trials\n', nFit, nF); end
    [Ss, Pt] = wrapScores(wrapFitBlock(B, q, M, o, nFit, F0, false, false), q.trialNum, q.lickTime);
end
if ismember(mode, ["shuffle", "both"]) && o.nShuffle > 0
    C = cell(o.nShuffle, 1); nf = []; if mode == "both", nf = nFit; end
    for c = 1:o.nShuffle
        if o.verbose, fprintf('  scoring: shuffled copy %d of %d (%s)\n', c, o.nShuffle, shf); end
        Tc = wrapShuffle(T, fit, shf, RandStream('mt19937ar', 'Seed', o.shuffleSeed + c - 1)); qc = Tc(fit, :);
        C{c} = wrapScores(wrapFitBlock(wrapBlock(qc, ses, 1, '', T.animal(1)), qc, M, o, nf, [], false, false), qc.trialNum, qc.lickTime);
    end
    Sh = wrapMeanScores(C);
end
R = wrapScoring(R, mode, Sw, Ss, Sh, Pt, struct('shuffle', shf, 'nShuffle', o.nShuffle * ismember(mode, ["shuffle", "both"]), 'shuffleSeed', o.shuffleSeed, 'nFit', nFit)); R.settings.runtime_s = toc;
if o.outDir ~= "", wrapSave(R, char(o.outDir)); end
if o.plot, ttPlotSessionFit(R, 'outDir', char(o.outDir)); end
if o.verbose, fprintf('ttFitSessionAll %s done in %.0f s\n', ses, R.settings.runtime_s); end
end
