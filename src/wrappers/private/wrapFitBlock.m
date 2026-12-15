function F = wrapFitBlock(B, q, M, o, nFit, ref, full, vb)
%WRAPFITBLOCK  Every model of the session wrapper fitted to one session, on all fitted trials or on the first nFit.
%
%   F = wrapFitBlock(B, q, M, o, nFit, ref, full, vb)
%
%   B     session structure of the fitted trials (wrapBlock), q their trial table
%   M     model lists (wrapDefaults), o options of ttFitSessionAll (distFamily, minBlock, nStarts,
%         staticFitRows)
%   nFit  [] for a fit on all fitted trials. Otherwise every model is fitted on the first nFit
%         fitted trials, and its per-trial quantities of all fitted trials are one-step predictions
%         with these parameters: the latent variables run forward through the later trials with
%         the observed lick times and outcomes.
%           distribution        family fitted to the first nFit lick times
%           policy models       MAP fit with the log-likelihood summed over the first nFit trials
%                               (ttFitSession 'llMask'), covariates centred on these trials
%           static regressions  ttStaticRegFit 'fitRows' "first70"
%           dynamic regressions ttRegFitSessions 'fitTrials' "first70"
%   ref   fit set of the same session on all fitted trials, or []. With ref, the MAP fit of a policy
%         model on the first nFit trials starts at the parameters of ref and then runs the nStarts
%         starts of ttFitSession.
%   full  true: parameter SD of the policy models and mean densities on the grid of the
%         distribution fit
%   vb    print one line per model
%   F.Z (wrapDist), F.rl, F.sreg, F.reg (struct arrays as taken by wrapSession), F.split, F.nFit
n = numel(B.tau); split = ~isempty(nFit); mask = []; if split, mask = (1:n)' <= nFit; end
if split, Z = wrapDist(q.lickTime, q.delay, o.distFamily, o.minBlock, nFit); else, Z = wrapDist(q.lickTime, q.delay, o.distFamily, o.minBlock); end
xg = zeros(0, 1); if full, xg = Z.curves{1}.x; end
rl = struct('label', {}, 'model', {}, 'theta', {}, 'sd', {}, 'fit', {}, 'prior', {}, 'cols', {}, 'dens', {});
for k = 1:numel(M.V)
    model = ttModel(M.V{k}{:}); Bk = B; a = {'nStarts', o.nStarts, 'sd', full && ~split};
    if split
        a = [a, {'llMask', mask}]; if model.nCov > 0, Bk.C = ttCovariateMatrix(B, model.cov, mask); end %#ok<AGROW>
    end
    if split && ~isempty(ref)
        a{2} = o.nStarts + 1; a = [a, {'start', ref.rl(k).theta(:)}]; %#ok<AGROW>
    elseif model.nCov > 0
        % first start: the fit of the same model without covariate terms, coefficients at 0
        nb = model.nParam - model.nCov;
        for j = 1:k - 1, if isequal(string(rl(j).model.names(:)), string(reshape(model.names(1:nb), [], 1))), a = [a, {'start', [rl(j).theta(:); zeros(model.nCov, 1)]}]; break; end, end %#ok<AGROW>
    end
    [theta, fitk] = ttFitSession(Bk, model, ttPrior(model), a{:}); [cols, dens] = wrapRL(theta, Bk, model, xg); sd = nan(model.nParam, 1); if isfield(fitk, 'sd'), sd = fitk.sd; end
    rl(k) = struct('label', M.labels(k), 'model', model, 'theta', theta, 'sd', sd, 'fit', fitk, 'prior', "ttPrior default", 'cols', cols, 'dens', dens);
    if vb, fprintf('  policy %s: log-likelihood per trial %.3f\n', model.shortName, fitk.logLik / height(q)); end
end
sreg = struct('label', {}, 'name', {}, 'S', {}, 'info', {}, 'cols', {}, 'dens', {}); fr = string(o.staticFitRows); if split, fr = "first70"; end
for k = 1:numel(M.sregs)
    m = M.sregs(k); cv = "none"; if ~isempty(m.cov), cv = m.cov; end
    [P, S, info] = ttStaticRegFit({B}, 'model', m.model, 'covariates', cv, 'single', "weak", 'fitRows', fr); [cols, dens] = wrapStatic(P, S, xg);
    sreg(k) = struct('label', m.label, 'name', m.name, 'S', S, 'info', info, 'cols', cols, 'dens', dens);
    if vb, fprintf('  static regression %s: log-likelihood per trial %.3f\n', m.name, S.logLik / S.nRows); end
end
reg = struct('label', {}, 'spec', {}, 'S', {}, 'settings', {}, 'cols', {}, 'dens', {}); ft = "all"; if split, ft = "first70"; end
for k = 1:numel(M.regs)
    [P, S, st] = ttRegFitSessions({B}, 'model', M.regs(k), 'settings', "self", 'fitTrials', ft); [cols, dens] = wrapReg(P, M.regs(k), S, xg);
    reg(k) = struct('label', M.regs(k).name, 'spec', M.regs(k), 'S', S, 'settings', st, 'cols', cols, 'dens', dens);
    if vb, fprintf('  regression %s: log predictive density per trial %.3f\n', M.regs(k).name, S.ll); end
end
if ~split, nFit = n; end
F = struct('Z', Z, 'rl', rl, 'sreg', sreg, 'reg', reg, 'split', split, 'nFit', nFit);
end
