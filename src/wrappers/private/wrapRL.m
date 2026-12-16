function [C, dens] = wrapRL(theta, B, model, xg)
%WRAPRL  Per-trial latent variables of a fitted policy model, one row per fitted trial.
%
%   [C, dens] = wrapRL(theta, B, model, xg)
%
%   Runs ttForward with the fitted parameters through the session block B (tau, R, trialNum).
%   Columns: trialNum, timedMedian (exp(u_z), s), uz (timed location, log s, history and covariate
%   terms included), step (move of the timed intercept after the trial, log s), delta (learning
%   signal of the trial), value (expected reward before the outcome) and rpe (signed prediction
%   error that drives the update of the timed location, both as defined in ttForward and NaN for
%   models without such an error), rho (reward rate before the trial), resp (posterior probability of the
%   early component given the lick), predMedian (median of the policy, s), surprise (log tau - mean
%   of log tau under the policy, log s), est (timed intercept before the trial minus the margin m_z
%   when the model has one, log s, NaN for the 'bayes' rule), piEarly (weight of the early component
%   on the trial, NaN for 'ln'), logLik (log density of the lick time, log 1/s), pit (policy CDF at
%   the lick time), covTerm (covariate term of the timed location, log s, 0 without covariates).
%   dens: mean over the trials of the policy density on the grid xg (1/s), for the families 'ln' and
%   'lnexp' (NaN otherwise). Empty theta gives a table without rows.
names = {'trialNum', 'timedMedian', 'uz', 'step', 'delta', 'value', 'rpe', 'rho', 'resp', 'predMedian', 'surprise', 'est', 'piEarly', 'logLik', 'pit', 'covTerm'};
if nargin < 4, xg = zeros(0, 1); end, dens = nan(numel(xg), 1);
if isempty(theta) || any(isnan(theta)), C = array2table(zeros(0, numel(names)), 'VariableNames', names); return; end
out = ttForward(theta, B, model, struct('predict', true)); n = numel(B.tau);
est = theta(model.idx.b_z) + [0; cumsum(out.step(1:end-1, 1))];
if isfield(model.idx, 'm_z'), est = est - theta(model.idx.m_z); end
if strcmp(model.rule, 'bayes'), est = nan(n, 1); end
ie = find(strcmp({model.chan.name}, 'ell')); pe = nan(n, 1); if ~isempty(ie), pe = 1 ./ (1 + exp(-out.u(:, ie))); end
ct = zeros(n, 1); if model.nCov > 0, if isfield(B, 'C'), Cm = B.C; else, Cm = ttCovariateMatrix(B, model.cov); end, ct = Cm * theta(model.iCov); end
C = table(B.trialNum(:), out.timedMedian, out.u(:, 1), out.step(:, 1), out.delta, out.value, out.rpe, [0; out.rho(1:end-1)], out.resp, out.predMedian, log(B.tau(:)) - out.predMeanLog, est, pe, out.loglik, out.pit, ct, 'VariableNames', names);
if ~isempty(xg) && any(strcmp(model.family, {'ln', 'lnexp'}))
    xg = xg(:); lx = log(xg); z = out.u(:, 1)'; sg = out.sigmaT(:)'; f = exp(-lx - log(sg) - 0.5 * log(2 * pi) - (lx - z).^2 ./ (2 * sg.^2));
    if strcmp(model.family, 'lnexp'), r = exp(out.u(:, 2))'; w = 1 ./ (1 + exp(-out.u(:, 3)))'; f = (1 - w) .* f + w .* r .* exp(-r .* xg); end
    dens = mean(f, 2);
end
end
