function [C, dens] = wrapStatic(P, S, xg)
%WRAPSTATIC  Per-trial columns of a static regression (ttStaticRegFit outputs P and S of one session).
%
%   [C, dens] = wrapStatic(P, S, xg)
%
%   Columns: trialNum, pred (median of the fitted distribution of the trial, s), mu (location, log
%   s), err (log lickTime - log pred), qExp (posterior probability of the exponential component
%   given the lick), logLik (log density of the lick time, log 1/s), pit (CDF at the lick time).
%   dens: mean over the design rows of the fitted density on the grid xg (1/s). Empty P gives a
%   table without rows.
names = {'trialNum', 'pred', 'mu', 'err', 'qExp', 'logLik', 'pit'};
if nargin < 3, xg = zeros(0, 1); end, dens = nan(numel(xg), 1);
if isempty(P), C = array2table(zeros(0, numel(names)), 'VariableNames', names); return; end
C = table(P.trialNum, P.pred, P.mu, P.err, P.qExp, P.logLik, P.pit, 'VariableNames', names);
if isempty(xg), return; end
xg = xg(:); lx = log(xg); m = P.mu'; sc = S.scale;
if isfinite(S.nu), dens = mean(tpdf((lx - m) / sc, S.nu) ./ (sc * xg), 2);
else, dens = mean((1 - S.wExp) * exp(-lx - log(sc) - 0.5 * log(2 * pi) - (lx - m).^2 / (2 * sc^2)) + S.wExp * S.rateExp * exp(-S.rateExp * xg), 2); end
end
