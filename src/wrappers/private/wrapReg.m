function C = wrapReg(P, spec)
%WRAPREG  Per-trial columns of a dynamic regression (ttRegFitSessions output P of one session).
%
%   C = wrapReg(P, spec)
%
%   Columns: trialNum, pred (median of the predictive distribution, s), bias (bias term before the
%   trial as a lick time: exp(bias) for log-scale models, the bias itself for models in s), biasLog
%   (log s), biasStep (change of the bias term after the trial, fitting scale), err (log lickTime -
%   log pred), qExp (posterior probability of the exponential component given the lick), w (weight
%   of the exponential component before the trial), logLik (log predictive density of the lick time,
%   log 1/s).
if spec.scale == "log", b = exp(P.bias); bl = P.bias; else, b = P.bias; bl = log(P.bias); bl(P.bias <= 0) = NaN; end
C = table(P.trialNum, P.pred, b, bl, P.biasStep, P.err, P.qExp, P.w, P.logLik, ...
    'VariableNames', {'trialNum', 'pred', 'bias', 'biasLog', 'biasStep', 'err', 'qExp', 'w', 'logLik'});
end
