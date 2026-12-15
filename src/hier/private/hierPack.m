function fit = hierPack(M, R, o)
%HIERPACK  Output structure of a static hierarchical fit from the design and the EM result.
%
%   fit = hierPack(M, R, o)
%
%   Fields as documented in ttHierFit.
d = numel(M.names); p = numel(M.fixedNames); S = M.nS; nA = M.nA; nP = numel(M.phases); mix = o.noise == "mix"; post = R.post; ses = M.ses;
se = reshape(sqrt(diag(post.Vb)), p, d)'; B = post.B; B(~M.mask) = NaN;
[sig, w, lam] = hierValues(M, R.par, o.noise); [m, v] = hierMoments(M, post.Eth, post.Cth);
lp = hierLogPdf(M.y, M.tsec, m, v, sig(ses), w(ses), pickRows(lam, ses), o.noise) - M.y;
Q = M.sessions; Q.nRows = M.i1 - M.i0 + 1; Q.nFitRows = accumarray(ses, double(M.fit), [S 1]);
Q.theta = post.Eth'; Q.thetaSD = sqrt(diagOf(post.Cth))';
if mix, Q.sigma = sig; Q.pi = w; Q.lambda = lam; else, Q.scale = sig; Q.nu = w; end
if nA > 0, Q.unit = M.units(M.sesAnimal); Q.unitEffect = post.Eu(:, M.sesAnimal)'; end
[jj, cc] = find(M.mask'); % cc: coefficient, jj: fixed-effect column, in the order of beta
fixed = table(M.names(cc)', M.fixedNames(jj)', B(sub2ind([d p], cc, jj)), se(sub2ind([d p], cc, jj)), 'VariableNames', {'coef', 'term', 'estimate', 'se'});
fixed.lo95 = fixed.estimate - 1.96 * fixed.se; fixed.hi95 = fixed.estimate + 1.96 * fixed.se;
V = table(M.names', 'VariableNames', {'coef'}); V.sdUpper = nan(d, 1); if nA > 0, V.sdUpper = sqrt(R.Su)'; end
if size(R.Sv, 1) == 1, V.sdSession = sqrt(R.Sv)'; else, for k = 1:nP, V.("sdSession_" + M.phases(k)) = sqrt(R.Sv(k, :))'; end, end
scale = struct(); tau = R.tau; nanIf = @(c, x) x * c / c;
if mix
    scale.phase = table(M.phases', R.par.g, R.par.h, R.par.k, 'VariableNames', {'phase', 'logSigma', 'logitPi', 'logLambda'});
    scale.sd = table(["logSigma"; "logitPi"; "logLambda"], [sqrt(tau.tsa); sqrt(tau.tpa); sqrt(tau.tla)] * nanIf(nA > 0, 1), [sqrt(tau.tss); [sqrt(tau.tps); sqrt(tau.tls)] * nanIf(o.scaleSessionEffects, 1)], 'VariableNames', {'effect', 'sdUpper', 'sdSession'});
else
    scale.phase = table(M.phases', R.par.g, R.par.nu, 'VariableNames', {'phase', 'logScale', 'nu'});
    scale.sd = table("logScale", sqrt(tau.tsa) * nanIf(nA > 0, 1), sqrt(tau.tss), 'VariableNames', {'effect', 'sdUpper', 'sdSession'});
end
U = table(M.units, 'VariableNames', {'unit'});
if nA > 0
    U.effect = post.Eu'; U.effectSD = sqrt(diagOf(post.Ku))'; U.logSigmaEffect = R.par.ga; if mix, U.logitPiEffect = R.par.ha; U.logLambdaEffect = R.par.ka; end
    U.Properties.VariableNames{'logSigmaEffect'} = char("log" + extractAfter(scale.phase.Properties.VariableNames{2}, 3) + "Effect");
end
oo = rmfield(o, 'init');
fit = struct('type', "static", 'names', M.names, 'fixedNames', M.fixedNames, 'phases', M.phases, 'B', B, 'seB', se, 'covB', post.Vb, 'fixed', fixed, 'variance', V, ...
    'sdUpper', sqrt(R.Su) * nanIf(nA > 0, 1), 'sdSession', sqrt(R.Sv), 'scale', scale, 'sessions', Q, 'units', U, 'standardisation', M.st, ...
    'nRows', numel(M.y), 'nFitRows', sum(M.fit), 'llFit', mean(lp(M.fit)), 'llHeldOut', mean(lp(~M.fit)), 'history', R.hist, 'nIter', R.nIter, 'converged', R.converged, 'change', R.change, 'options', oo);
fit.state = struct('Sv', R.Sv, 'Su', R.Su, 'par', R.par, 'tau', R.tau, 'wrow', R.wrow, 'A', R.A, 'b', R.b, 'Eth', post.Eth, 'Cth', post.Cth, 'Lam', post.Lam, 'h', post.h, 'La', post.La, 'Ha', post.Ha, 'G', post.G, 'beta', post.beta, ...
    'mask', M.mask, 'rowSession', ses, 'rowTrialNum', M.trialNum, 'session', M.sessions.session);
end
function x = pickRows(lam, ses)
if isempty(lam), x = []; else, x = lam(ses); end
end
function D = diagOf(C)
d = size(C, 1); C = reshape(C, d * d, []); D = C(1:d+1:d*d, :);
end
