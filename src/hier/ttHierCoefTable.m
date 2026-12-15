function T = ttHierCoefTable(fit)
%TTHIERCOEFTABLE  Per-session coefficient table of a hierarchical fit, one scalar column per coefficient.
%
%   T = ttHierCoefTable(fit)
%
%   fit is the output of ttHierFit or ttHierDyn. T has one row per session with the columns of
%   D.sessions carried by the fit (animal, session, sessionIndex, phase, group, ...), nRows,
%   nFitRows, and for every coefficient <name> (posterior mean of theta_s, log s for the intercept
%   and log s per SD of the regressor for the slopes) and <name>_sd (posterior SD), then sigma (log
%   s), pi, lambda (1/s) or scale, nu, and stepSD (dynamic fit, log s per trial).
%   The table has the layout expected by ttGroupCompare (columns animal, group, phase and one
%   column per measure), for example
%     G = ttGroupCompare(ttHierCoefTable(fit), 'intercept', 'A', 'B', 'by', 'phase');
Q = fit.sessions; T = removevars(Q, intersect({'theta', 'thetaSD', 'theta0', 'unitEffect'}, Q.Properties.VariableNames));
keep = intersect({'sigma', 'pi', 'lambda', 'scale', 'nu', 'stepSD'}, T.Properties.VariableNames, 'stable'); tail = T(:, keep); T = removevars(T, keep);
for j = 1:numel(fit.names), n = char(fit.names(j)); T.(n) = Q.theta(:, j); T.([n '_sd']) = Q.thetaSD(:, j); end
T = [T, tail];
end
