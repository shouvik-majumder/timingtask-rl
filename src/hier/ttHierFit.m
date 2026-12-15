function fit = ttHierFit(D, varargin)
%TTHIERFIT  Hierarchical (mixed-effects) static regression of log lick time, fitted jointly over the sessions of a cohort or of one animal.
%
%   fit = ttHierFit(D)
%   fit = ttHierFit(D, 'regressors', "history+preCue+within", 'fixedEffects', "phase+session", 'noise', "mix")
%   fit = ttHierFit(D, 'fitRows', inFit, 'maxIter', 200, 'verbose', false)
%
%   D is a dataset structure (ttBuildDataset, ttSimulateDataset, ttHierSimulate).
%     D.trials    animal, session, trialNum, lickTime (s), rewarded, cued, and for the before-cue
%                 covariates the columns preCue_tSession, preCue_cueInterval, preCue_nLicks,
%                 preCue_stopLickPeriod, preCue_stopLickTimer, preCue_sinceLastLick,
%                 preCue_itiLicks, preCue_itiDuration, preCue_itiLickRate
%     D.sessions  animal, session, sessionIndex, and optionally phase, stageIndex, date
%   The delay of a trial is not read. Group labels are not read.
%
%   Model. Scored trial t of session s of animal a(s), tau_t = lick time (s), y_t = log tau_t,
%   R_t = +1 rewarded, -1 not rewarded. The scored sequence of a session is its cued trials with a
%   finite positive lick time in trialNum order. Design rows are positions max(4, lags + 1)..n.
%     location      mu_t = x_t' theta_s
%     coefficients  theta_s = B f_s + u_a + v_s,  u_a ~ N(0, diag(Su)),  v_s ~ N(0, diag(Sv_phase(s)))
%     "mix"         p(tau_t) = (1 - pi_s) LogNormal(tau_t; mu_t, sigma_s^2) + pi_s Exponential(tau_t; lambda_s)
%                   log sigma_s  = g_phase + ga_a + gs_s
%                   logit pi_s   = h_phase + ha_a + hs_s
%                   log lambda_s = k_phase + ka_a + ks_s
%                   ga, ha, ka ~ N(0, variance per effect over animals), gs, hs, ks ~ N(0, variance
%                   per effect over sessions)
%     "t"           y_t = mu_t + s_s e_t,  e_t ~ Student t(nu_phase),  log s_s = g_phase + ga_a + gs_s
%   Regressors x_t = [1, history, before-cue covariates, within-session terms]
%     history       y and R of the scored trials at lags 1..lags: logLick1, reward1, logLick2, ...
%     preCue        the nine preCue_* columns, each transformed sign(v) log(1 + |v|) and clipped to
%                   [-12, 12]
%     within        logTrialNum = log(1 + trialNum) and cumRewards = (rewarded trials of the
%                   session before trial t, all trials of D.trials counted) / 100
%   Every regressor except the intercept is centred and scaled with the mean and SD of the fitting
%   rows of its phase, and undefined values are set to 0 afterwards. The intercept is the location
%   at the phase average of the regressors. Slopes are in log s per SD of the regressor.
%   Session-level fixed effects f_s (every column enters every coefficient)
%     "constant"    f_s = 1
%     "phase"       one indicator per phase
%     "session"     logSessionIndex = log sessionIndex, stageIndex, logDaysSincePrev = log(1 +
%                   calendar days since the animal's previous session), each centred and scaled
%                   over sessions, undefined values (first session, missing date) set to 0. A
%                   covariate that is undefined or constant over all sessions is left out.
%     'extraFixed'  numeric columns of D.sessions added as they are (for example a 0/1 protocol
%                   indicator). A column that is 0 for every session is left out.
%
%   Options
%     'regressors'   "history", "history+preCue", "history+within", "history+preCue+within", or
%                    "auto" (default): "history+preCue+within" when D.trials holds the nine preCue_*
%                    columns, each with finite values, and "history+within" otherwise. A set with
%                    preCue raises an error when a column is absent or has no finite value.
%     'lags'         history lags. Default 2.
%     'fixedEffects' "constant", "phase", "phase+session" (default), "constant+session"
%     'extraFixed'   names of columns of D.sessions. Default none.
%     'noise'        "mix" (default) or "t"
%     'sessionVariance'      "phase" (default): one diagonal Sv per phase. A phase with fewer than 3
%                    fitted sessions takes the variance pooled over all sessions. "pooled": one Sv.
%     'scaleSessionEffects'  session effects hs, ks on logit pi and log lambda. Default true.
%     'upperLevel'   "animal" (default), "animalPhase" (u indexed by animal and phase) or "none".
%                    With one animal in D the model has no upper level: theta_s = B f_s + v_s and
%                    the scale effects ga, ha, ka are absent.
%     'rows'         trials of the scored sequence: logical vector over the rows of D.trials or name
%                    of a logical column. Default D.trials.cued.
%     'fitRows'      rows that enter the fit, in the same form. Default all. The other design rows
%                    are predicted by ttHierPredict from the fit (held-out rows).
%     'maxIter'      Default 200.   'tol'  Default 5e-4.
%     'init'         fit structure of an earlier call on the same D and options: starting values
%     'verbose'      Default true.
%   Named forms: history only ('regressors', "history", 'fixedEffects', "constant"), history and
%   before-cue covariates ("history+preCue", "constant"), with within-session terms
%   ("history+preCue+within", "constant"), with session labels ("history+preCue+within",
%   "phase+session").
%
%   Fitting: variational EM with the factorisation q(component indicators or t weights) q(B, u, v).
%     E-step  Given the row weights the location model is linear Gaussian. The joint posterior of
%             B (flat prior), u and v follows from nested Schur complements over per-session
%             cross-products: v_s is integrated out per session, u_a per animal, and B follows by
%             generalised least squares. Row weights: q_t = posterior probability of the log-normal
%             component ("mix", row precision q_t / sigma_s^2) or w_t = (nu + 1) / (nu + E[e_t^2] /
%             s_s^2) ("t"), with E[e_t^2] = (y_t - x_t' E theta_s)^2 + x_t' Cov(theta_s) x_t.
%     M-step  Su and Sv from the posterior second moments of u and v. Scale effects by maximum a
%             posteriori given the expected sufficient statistics (Newton iterations), their
%             variances from the mode and a diagonal Laplace curvature. nu_phase by
%             one-dimensional maximisation every fifth iteration.
%     Stop    after maxIter iterations, or after iteration 42 when no random-effect SD
%             (coefficients and scale effects) changed by more than tol over 5 iterations.
%   Starting values: Sv = 1 (intercept) and 0.05, Su = 0.3 and 0.02, sigma = 0.8 SD of y per
%   phase, pi = 0.1, lambda = 1 / mean lick time per phase, nu = 5, effect variances 0.05 (log
%   sigma), 0.5 (animal effects of logit pi, log lambda), 0.3 (session effects), row weights 1.
%
%   Output
%     fit.names, fit.fixedNames, fit.phases   coefficient names (1 x d), columns of f_s (1 x p), phases
%     fit.B, fit.seB    d x p estimate of B and its SE (square root of the diagonal of the inverse
%                       marginal precision of B, u and v integrated out, row weights fixed)
%     fit.covB          d p x d p covariance of B, entry (j - 1) p + c for coefficient j and column c
%     fit.fixed         table: coef, term, estimate, se, lo95, hi95 (estimate -+ 1.96 se), log s
%                       (intercept) or log s per SD of the regressor, per unit of the term
%     fit.variance      table: coef, sdUpper (sqrt Su), sdSession or sdSession_<phase> (sqrt Sv)
%     fit.sdUpper, fit.sdSession   the same as arrays (1 x d, nPhase x d or 1 x d)
%     fit.scale.phase   table: phase, logSigma, logitPi, logLambda ("mix") or logScale, nu ("t")
%     fit.scale.sd      table: effect, sdUpper, sdSession (SD of the scale effects)
%     fit.sessions      the rows of D.sessions with design rows, in animal and sessionIndex order,
%                       plus nRows, nFitRows, theta (1 x d posterior mean of theta_s), thetaSD,
%                       sigma (log s), pi, lambda (1/s) or scale, nu, unit, unitEffect (E u_a)
%     fit.units         table: unit, effect (E u_a), effectSD, and the scale effects of the unit
%     fit.standardisation   phases, mu and sd (nPhase x d - 1) of the regressors, fixedMu and
%                       fixedSd of the session covariates
%     fit.llFit, fit.llHeldOut   mean log predictive density of lick time (nats per trial, density
%                       per s) over the fitting rows and over the other design rows. Predictive
%                       distribution of a row: log-normal location x_t' E theta_s and variance
%                       sigma_s^2 + x_t' Cov(theta_s) x_t, with pi_s and lambda_s ("mix"), or t
%                       scale sqrt(s_s^2 + x_t' Cov(theta_s) x_t) ("t").
%     fit.nRows, fit.nFitRows, fit.history (log density of log lick time per iteration),
%     fit.nIter, fit.converged, fit.change, fit.options, fit.state (variances, scale effects, row
%     weights and session cross-products for ttHierDyn, ttHierPredict and ttHierGroupTest)
%
%   See also ttHierDyn, ttHierPredict, ttHierGroupTest, ttHierCoefTable, ttHierPlot, ttFitCohort.
o = hierOptions(D, varargin{:}); M = hierDesign(D, o);
init = []; if ~isempty(o.init), init = o.init; if isfield(init, 'state'), init = init.state; end, hierCheckRows(M, init); end
if o.verbose, fprintf('ttHierFit: %d sessions, %d upper-level units, %d rows (%d fitted), %d coefficients, %d fixed-effect columns, noise %s\n', M.nS, M.nA, numel(M.y), sum(M.fit), numel(M.names), numel(M.fixedNames), o.noise); end
R = hierEM(M, o, init); fit = hierPack(M, R, o);
if o.verbose, fprintf('ttHierFit: %d iterations, log density per trial %.4f (fitting rows), %.4f (other rows)\n', fit.nIter, fit.llFit, fit.llHeldOut); end
end
