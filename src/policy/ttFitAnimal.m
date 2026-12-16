function Res = ttFitAnimal(D, animal, model, varargin)
%TTFITANIMAL  Fit one model to every session of one animal: empirical-Bayes prior, then a MAP fit per session.
%
%   Res = ttFitAnimal(D, 'M01', ttModel('family', 'lnexp', 'timed', 'historyLearn', 'early', 'fixed'))
%   Res = ttFitAnimal(D, animal, model, 'ebIter', 8, 'nStarts', 3, 'sessions', {...}, 'outDir', ..., 'save', true, 'sd', false, 'base', ResBase)
%
%   Model without covariates. Empirical Bayes: repeat { MAP-fit every session with one start under
%   the current prior, then move the prior mean towards the across-session mean and the precision towards
%   shrink / variance (clipped to prior.wMin..wMax) with damping eta }. Then a final MAP fit with
%   nStarts starts under the final prior and a forward pass for the trial-by-trial latent variables.
%
%   Model with covariates (model.nCov > 0). The model without the covariate terms is fitted first by
%   the procedure above ('base' passes the result of an earlier call for the same sessions). The
%   prior starts at ttPrior(model) (b: mean 0, precision 1). In every empirical-Bayes round each
%   session has one MAP fit that starts from its previous solution (first round: the parameters of
%   the model without covariates with b = 0), followed by the same update of the prior. The final
%   fit under the final prior keeps the better of two starts: the previous solution, and the
%   parameters of the model without covariates with b = 0. Covariates are transformed and centred
%   on the mean of the session's fitted trials (ttCovariateMatrix).
%
%   Sessions run in parallel when a parallel pool is open (no pool is started).
%
%   Res.params  one row per session: parameters, logLik, llPerTrial, BIC, AIC, exitflag, nFit
%               (number of trials in the likelihood), plus the session columns of D.sessions
%   Res.sd      with 'sd' true, one row per session: session and the posterior SD of every
%               parameter (ttPosteriorSD under the final prior, NaN for a parameter at a bound)
%   Res.trials  one row per fitted trial: session, trialNum, tau, R, delay, loglik, timedMedian,
%               u_<channel>, step_<channel>, resp, delta, rho, predMedian, predMeanLog, pit
%   Res.prior, Res.model, Res.eb (prior history), Res.fitOptions, Res.base (model with covariates)
%   Saved to <outDir>/<animal>_<model.shortName>.mat when 'save' is true.
p = inputParser;
p.addParameter('ebIter', 8, @isnumeric); p.addParameter('nStarts', 3, @isnumeric); p.addParameter('sessions', {}, @(x) iscell(x) || isstring(x));
p.addParameter('outDir', '', @ischar); p.addParameter('save', true, @islogical); p.addParameter('minTrials', 50, @isnumeric);
p.addParameter('eta', 0.3, @isnumeric); p.addParameter('shrink', 3, @isnumeric); p.addParameter('verbose', true, @islogical);
p.addParameter('sd', false, @islogical); p.addParameter('base', [], @(x) isempty(x) || isstruct(x));
p.parse(varargin{:}); o = p.Results;
if o.save && isempty(o.outDir), error('ttFitAnimal:outDir', 'outDir is required when save is true'); end
if o.save && ~exist(o.outDir, 'dir'), mkdir(o.outDir); end
[Bs, S] = ttSessionBlocks(D, animal, 'sessions', o.sessions, 'minTrials', o.minTrials);
nS = numel(Bs); if nS < 2, error('ttFitAnimal:sessions', 'fewer than 2 sessions for %s', animal); end
hasCov = isfield(model, 'nCov') && model.nCov > 0; nP = model.nParam; eb = struct('mu', {{}}, 'w', {{}}); base = []; th0 = zeros(nS, nP); warm = th0;
M = 0; try, pool = gcp('nocreate'); if ~isempty(pool), M = pool.NumWorkers; end, catch, end
if o.verbose, fprintf('ttFitAnimal %s %s: %d sessions, %d parameters\n', animal, model.shortName, nS, nP); end
if hasCov
    for s = 1:nS, Bs{s}.C = ttCovariateMatrix(Bs{s}, model.cov); end
    base = o.base; m0 = baseModel(model);
    if isempty(base), base = ttFitAnimal(D, animal, m0, 'ebIter', o.ebIter, 'nStarts', o.nStarts, 'sessions', o.sessions, 'save', false, 'minTrials', o.minTrials, 'eta', o.eta, 'shrink', o.shrink, 'verbose', o.verbose); end
    [tf, loc] = ismember(S.session, base.params.session); if ~all(tf), error('ttFitAnimal:base', 'the base fit lacks session %s', S.session(find(~tf, 1))); end
    th0 = [base.params{loc, m0.names}, zeros(nS, model.nCov)]; warm = th0;
end
prior = ttPrior(model);
for it = 1:o.ebIter
    th = nan(nS, nP);
    if hasCov
        parfor (s = 1:nS, M), th(s, :) = ttFitSession(Bs{s}, model, prior, 'nStarts', 1, 'start', warm(s, :)', 'maxFunEvals', 8000)'; end
        warm = th;
    else
        parfor (s = 1:nS, M), th(s, :) = ttFitSession(Bs{s}, model, prior, 'nStarts', 1)'; end
    end
    ok = all(isfinite(th), 2); if sum(ok) < 2, break; end
    empMu = mean(th(ok, :), 1)'; empVar = max(var(th(ok, :), 0, 1)', 1e-4);
    rawW = min(max(o.shrink ./ empVar, prior.wMin), prior.wMax);
    newMu = (1 - o.eta) * prior.mu + o.eta * empMu; newW = (1 - o.eta) * prior.w + o.eta * rawW;
    newMu = min(max(newMu, model.lb(:)), model.ub(:));
    dW = norm(newW - prior.w); prior.mu = newMu; prior.w = newW; eb.mu{end+1} = newMu; eb.w{end+1} = newW;
    if o.verbose, fprintf('  EB %2d: |dw| %.3f\n', it, dW); end
    if dW < 1e-3, break; end
end
prior.source = sprintf('empirical Bayes, %d iterations, %d sessions', numel(eb.mu), nS);
th = nan(nS, nP); ll = nan(nS, 1); ef = nan(nS, 1); trs = cell(nS, 1); sd = nan(nS, nP); wantSD = o.sd; nSt = o.nStarts;
parfor (s = 1:nS, M)
    if hasCov
        [t, fit] = ttFitSession(Bs{s}, model, prior, 'nStarts', 1, 'start', warm(s, :)', 'maxFunEvals', 8000);
        [t2, fit2] = ttFitSession(Bs{s}, model, prior, 'nStarts', 1, 'start', th0(s, :)', 'maxFunEvals', 8000);
        if fit2.negLogPost < fit.negLogPost, t = t2; fit = fit2; end
    else
        [t, fit] = ttFitSession(Bs{s}, model, prior, 'nStarts', nSt);
    end
    th(s, :) = t'; ll(s) = fit.logLik; ef(s) = fit.exitflag; trs{s} = trialTable(t, Bs{s}, model);
    if wantSD, sd(s, :) = ttPosteriorSD(t, Bs{s}, model, prior)'; end
end
n = cellfun(@(b) numel(b.tau), Bs)';
P = [S, array2table(th, 'VariableNames', model.names)];
P.logLik = ll; P.llPerTrial = ll ./ n; P.BIC = -2 * ll + nP * log(n); P.AIC = -2 * ll + 2 * nP; P.exitflag = ef; P.nFit = n;
Res = struct('animal', string(animal), 'params', P, 'trials', vertcat(trs{:}), 'prior', prior, 'model', model, 'eb', eb, 'fitOptions', o);
if o.sd, Res.sd = [S(:, 'session'), array2table(sd, 'VariableNames', model.names)]; end
if hasCov, Res.fitOptions.base = []; Res.base = rmfield(base, 'trials'); end
if o.save, save(fullfile(o.outDir, sprintf('%s_%s.mat', animal, model.shortName)), 'Res'); end
if o.verbose, fprintf('ttFitAnimal %s %s done: median log-likelihood per trial %.4f\n', animal, model.shortName, median(P.llPerTrial)); end
end
function m0 = baseModel(model)
% the same model without covariate terms
m0 = ttModel('family', model.family, 'timed', model.timed, 'early', model.early, 'signal', model.signal, 'rule', model.rule, 'tieRates', model.tieRates, 'margin', model.margin, 'wRule', model.wRule, ...
    'interaction', model.interaction, 'width', model.width, 'state', model.state, 'nLags', model.nLags, 'warmup', model.warmup, 'beta', model.beta, 'earlyShareAlpha', model.earlyShareAlpha);
end
function tr = trialTable(theta, B, model)
out = ttForward(theta, B, model, struct('predict', true)); n = numel(B.tau);
tr = table(repmat(string(B.session), n, 1), repmat(B.sessionIndex, n, 1), B.trialNum(:), B.tau(:), B.R(:), B.delay(:), out.loglik, out.timedMedian, out.resp, out.delta, out.rho, out.predMedian, out.predMeanLog, out.pit, ...
    'VariableNames', {'session', 'sessionIndex', 'trialNum', 'tau', 'R', 'delay', 'loglik', 'timedMedian', 'resp', 'delta', 'rho', 'predMedian', 'predMeanLog', 'pit'});
for c = 1:numel(model.chan), tr.(['u_', model.chan(c).name]) = out.u(:, c); tr.(['step_', model.chan(c).name]) = out.step(:, c); end
end
