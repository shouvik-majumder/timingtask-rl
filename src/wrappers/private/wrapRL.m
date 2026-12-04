function C = wrapRL(theta, B, model)
%WRAPRL  Per-trial latent variables of a fitted policy model, one row per fitted trial.
%
%   C = wrapRL(theta, B, model)
%
%   Runs ttForward with the fitted parameters through the session block B (tau, R, trialNum).
%   Columns: trialNum, timedMedian (exp(u_z), s), uz (timed location, log s, history terms included),
%   step (move of the timed intercept after the trial, log s), delta (learning signal of the trial),
%   rho (reward rate before the trial), resp (posterior probability of the early component given the
%   lick), predMedian (median of the policy, s), surprise (log tau - mean of log tau under the policy,
%   log s), est (timed intercept before the trial minus the margin m_z when the model has one, log s,
%   NaN for the 'bayes' rule), piEarly (weight of the early component on the trial, NaN for 'ln'),
%   logLik (log density of the lick time, log 1/s).
out = ttForward(theta, B, model, struct('predict', true)); n = numel(B.tau);
est = theta(model.idx.b_z) + [0; cumsum(out.step(1:end-1, 1))];
if isfield(model.idx, 'm_z'), est = est - theta(model.idx.m_z); end
if strcmp(model.rule, 'bayes'), est = nan(n, 1); end
ie = find(strcmp({model.chan.name}, 'ell')); pe = nan(n, 1); if ~isempty(ie), pe = 1 ./ (1 + exp(-out.u(:, ie))); end
C = table(B.trialNum(:), out.timedMedian, out.u(:, 1), out.step(:, 1), out.delta, [0; out.rho(1:end-1)], out.resp, out.predMedian, log(B.tau(:)) - out.predMeanLog, est, pe, out.loglik, ...
    'VariableNames', {'trialNum', 'timedMedian', 'uz', 'step', 'delta', 'rho', 'resp', 'predMedian', 'surprise', 'est', 'piEarly', 'logLik'});
end
