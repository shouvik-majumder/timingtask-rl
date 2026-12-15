function [C, dens] = wrapReg(P, spec, S, xg)
%WRAPREG  Per-trial columns of a dynamic regression (ttRegFitSessions output P of one session).
%
%   [C, dens] = wrapReg(P, spec, S, xg)
%
%   Columns: trialNum, pred (median of the predictive distribution, s), bias (bias term before the
%   trial as a lick time: exp(bias) for log-scale models, the bias itself for models in s), biasLog
%   (log s), biasStep (change of the bias term after the trial, fitting scale), err (log lickTime -
%   log pred), qExp (posterior probability of the exponential component given the lick), w (weight
%   of the exponential component before the trial), logLik (log predictive density of the lick time,
%   log 1/s), biasSD (posterior SD of the bias term before the trial, fitting scale), biasSmooth
%   (bias term given all trials of the session, as a lick time, s), biasSmoothLog (fitting scale),
%   biasSmoothSD (its SD, fitting scale), pit (predictive CDF at the lick time).
%   dens: mean over the trials of the predictive density on the grid xg (1/s), for the mixture, the
%   Gaussian and the Student-t models (NaN otherwise). S is the session row of ttRegFitSessions.
%   Empty P gives a table without rows.
names = {'trialNum', 'pred', 'bias', 'biasLog', 'biasStep', 'err', 'qExp', 'w', 'logLik', 'biasSD', 'biasSmooth', 'biasSmoothLog', 'biasSmoothSD', 'pit'};
if nargin < 4, xg = zeros(0, 1); end, dens = nan(numel(xg), 1);
if isempty(P), C = array2table(zeros(0, numel(names)), 'VariableNames', names); return; end
if spec.scale == "log", b = exp(P.bias); bl = P.bias; bs = exp(P.biasSmooth); else, b = P.bias; bl = log(P.bias); bl(P.bias <= 0) = NaN; bs = P.biasSmooth; end
C = table(P.trialNum, P.pred, b, bl, P.biasStep, P.err, P.qExp, P.w, P.logLik, P.biasSD, bs, P.biasSmooth, P.biasSmoothSD, P.pit, 'VariableNames', names);
if isempty(xg), return; end
xg = xg(:); lx = log(xg); sd = sqrt(P.predVar)'; ln = @(m) exp(-lx - log(sd) - 0.5 * log(2 * pi) - (lx - m).^2 ./ (2 * sd.^2));
if spec.noise == "mix"
    r = P.rate'; w = P.w'; dens = mean((1 - w) .* ln(log(P.predTimed)') + w .* r .* exp(-r .* xg), 2);
elseif spec.scale == "log" && spec.noise == "gauss"
    dens = mean(ln(log(P.pred)'), 2);
elseif spec.scale == "log" && spec.noise == "t" && S.nu > 0
    dens = mean(tpdf((lx - log(P.pred)') ./ sd, S.nu) ./ (sd .* xg), 2);
elseif spec.scale == "sec" && spec.noise == "gauss"
    dens = mean(exp(-0.5 * ((xg - P.pred') ./ sd).^2) ./ (sd * sqrt(2 * pi)), 2);
end
end
