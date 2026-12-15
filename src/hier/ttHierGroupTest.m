function G = ttHierGroupTest(D, fit, varargin)
%TTHIERGROUPTEST  Group x phase fixed effects for pairs of groups of animals in the hierarchical static regression, with a permutation test over animals.
%
%   G = ttHierGroupTest(D, fit, 'pairs', ["Het", "WT"])
%   G = ttHierGroupTest(D, fit, 'pairs', ["A_mut", "A_wt"; "B_mut", "B_wt"], 'stratum', "line", 'reference', "C57", ...
%                       'coefficients', ["intercept", "logLick1"], 'nPerm', 1000, 'seed', 1)
%
%   D is the dataset and fit the static fit of ttHierFit on it. The model of fit (regressors, rows,
%   session-level fixed effects, noise, variance structure) is extended with additional columns of
%   f_s. The group labels enter this model only. fit is unchanged.
%   'pairs'    n x 2 string array of group labels (column 'group' of D.sessions, or 'groupColumn').
%              The effect of a pair is first group minus second group. An animal belongs to at most
%              one pair.
%   'stratum'  name of a column of D.sessions that partitions the animals (for example the line).
%              The two groups of a pair form one stratum. Default: every pair is a stratum and the
%              animals outside the pairs form the stratum "other".
%   Additional columns of f_s
%     stratum x phase   one indicator per stratum and phase with sessions, except a reference
%                       stratum per phase ('reference' when it has sessions in the phase, the first
%                       stratum in sorted order otherwise)
%     group x phase     for every pair and phase with animals of both groups, an indicator of the
%                       sessions of the first group
%   The additional columns enter the coefficients named by 'coefficients' (default: intercept, the
%   history regressors at lag 1 and the before-cue covariates) and are fixed at 0 for the others.
%   A group effect is the coefficient of a group x phase column: first minus second group of the
%   same stratum and phase, in log s (intercept) or log s per SD of the regressor (slopes, SD per
%   phase over the fitting rows).
%
%   Estimation ('refit')
%     false (default)  No EM. Row weights, variance components and scale effects are those of fit,
%                      which was estimated without the group labels. B of the extended model
%                      follows by generalised least squares. The statistic is the same function of
%                      the labels for the observed assignment and for every permutation draw.
%     true             Row weights, variance components and scale effects of the extended model
%                      are estimated by EM with the observed labels, and the permutation draws
%                      reuse them.
%
%   Tests
%     Wald         SE from the inverse marginal precision of B (u and v integrated out, row weights
%                  fixed). Joint chi-square statistics b' V^-1 b per pair (all phases and
%                  coefficients), per pair and coefficient (over phases) and per pair and phase
%                  (over coefficients).
%     Permutation  The labels of a pair are permuted over its animals (group sizes kept), nPerm
%                  draws. A draw that leaves a group x phase cell without animals of one group is
%                  discarded. Row weights, variance components and scale effects are held at the
%                  values of the estimation step, B is re-estimated by generalised least squares,
%                  and the joint statistics are recomputed. p = (1 + number of draws with statistic
%                  >= observed) / (1 + draws kept). Per effect: sdPerm is the SD of the estimate
%                  over draws and pPerm uses the absolute estimate as the statistic.
%
%   Rejection rate of the joint permutation test (all coefficients and phases of a pair) at the
%   0.05 level on cohorts of ttHierSimulate without a group effect, 199 draws, 12 coefficients
%   with group columns:
%     cohort                                                 tests   'refit', false   'refit', true
%     2 lines of 6 + 6 animals, 4 phases (48 df),             80        0.013           0.200
%       40 cohorts
%     3 lines of 12 + 8, 15 + 8 and 7 + 6 animals,           300        0.047           0.203
%       6 phases (72 df), 100 cohorts                                (0.026 to 0.077) (0.159 to 0.253)
%   In parentheses: 95 % binomial interval (Clopper-Pearson). Per coefficient (joint over phases,
%   6 df, second cohort type, 3,600 tests): 0.044 and 0.083.
%
%   Options
%     'groupColumn'   Default "group".
%     'nPerm'         Default 1000.     'seed'  Default 1.
%     'refit'         Default false. See Estimation.
%     'warmStart'     with 'refit', true. true (default): the EM starts from the state of fit.
%                     false: from the starting values of ttHierFit.
%     'maxIter'       Default: that of fit.
%     'permLabels'    table with the variables animal (the animals of the pairs) and isFirst
%                     (logical, animals x draws: membership of the first group of the animal's pair
%                     in each draw). Replaces the random draws.
%     'verbose'       Default: that of fit.
%
%   Output
%     G.effects   one row per pair, phase and coefficient: groupA, groupB, stratum, phase, coef,
%                 estimate, se, lo95, hi95 (estimate -+ 1.96 se), z, pWald, nAnimalsA, nAnimalsB,
%                 nSessionsA, nSessionsB, sdPerm, pPerm, nPerm (draws kept)
%     G.tests     joint tests: groupA, groupB, coef ("all" or a coefficient), phase ("all" or a
%                 phase), chi2, df, pWald, pPerm, nPerm
%     G.fit       fit structure of the extended model (as ttHierFit, fit.fixed holds every fixed
%                 effect, with the terms stratum:<stratum>:<phase> and group:<groupA>:<phase>)
%     G.pairs, G.coefficients, G.options
%
%   See also ttHierFit, ttHierPlot, ttGroupCompare.
p = inputParser; p.addParameter('pairs', strings(0, 2), @(x) isstring(x) || iscellstr(x)); p.addParameter('groupColumn', "group", @(x) ischar(x) || isstring(x));
p.addParameter('stratum', "", @(x) ischar(x) || isstring(x)); p.addParameter('reference', "", @(x) ischar(x) || isstring(x)); p.addParameter('coefficients', strings(1, 0), @(x) ischar(x) || isstring(x) || iscellstr(x));
p.addParameter('nPerm', 1000, @isnumeric); p.addParameter('seed', 1, @isnumeric); p.addParameter('warmStart', true, @islogical); p.addParameter('maxIter', [], @isnumeric); p.addParameter('refit', false, @islogical);
p.addParameter('permLabels', [], @(x) isempty(x) || istable(x)); p.addParameter('verbose', [], @(x) isempty(x) || islogical(x)); p.parse(varargin{:}); og = p.Results;
if fit.type ~= "static", error('ttHier:group', 'ttHierGroupTest needs a static fit of ttHierFit'); end
pairs = string(og.pairs); if size(pairs, 2) ~= 2 || isempty(pairs), error('ttHier:group', '''pairs'' is an n x 2 array of group labels'); end
o = fit.options; o.init = []; if ~isempty(og.maxIter), o.maxIter = og.maxIter; end, if ~isempty(og.verbose), o.verbose = og.verbose; end
M = hierDesign(D, o); hierCheckRows(M, fit.state); Q = M.sessions; S = M.nS; d = numel(M.names); p0 = numel(M.fixedNames); nPair = size(pairs, 1); phases = M.phases; nP = numel(phases);
gc = char(og.groupColumn); if ~ismember(gc, Q.Properties.VariableNames), error('ttHier:group', 'D.sessions has no column %s', gc); end
grp = string(Q.(gc)); [animals, ia, sesAn] = unique(Q.animal); aGrp = grp(ia); nAn = numel(animals);
if any(grp ~= aGrp(sesAn)), error('ttHier:group', 'an animal has sessions with different group labels'); end
[inA, pa] = ismember(aGrp, pairs(:, 1)); [inB, pb] = ismember(aGrp, pairs(:, 2)); aPair = pa + pb; aFirst = inA;
if any(inA & inB) || numel(unique(pairs(:))) < numel(pairs), error('ttHier:group', 'a group label appears in more than one place of ''pairs'''); end
for k = 1:nPair, if ~any(aPair == k & aFirst) || ~any(aPair == k & ~aFirst), error('ttHier:group', 'pair %s / %s: a group has no animal with design rows', pairs(k, 1), pairs(k, 2)); end, end
% strata
if strlength(string(og.stratum)) > 0
    sc = char(og.stratum); if ~ismember(sc, Q.Properties.VariableNames), error('ttHier:group', 'D.sessions has no column %s', sc); end
    aStr = string(Q.(sc)(ia)); pStr = strings(nPair, 1);
    for k = 1:nPair
        u = unique(aStr(aPair == k)); if numel(u) ~= 1 || any(aStr == u(1) & aPair ~= k), error('ttHier:group', 'pair %s / %s: the two groups do not form one stratum of %s', pairs(k, 1), pairs(k, 2), sc); end
        pStr(k) = u;
    end
else
    pStr = pairs(:, 1) + "|" + pairs(:, 2); aStr = repmat("other", nAn, 1); aStr(aPair > 0) = pStr(aPair(aPair > 0));
end
sStr = aStr(sesAn); sPair = aPair(sesAn); ph = M.sesPhase; E = zeros(S, 0); en = strings(1, 0);
for k = 1:nP
    pres = unique(sStr(ph == k))'; if isempty(pres), continue; end
    ref = pres(1); if ismember(string(og.reference), pres), ref = string(og.reference); end
    for s = pres(pres ~= ref), E = [E, double(sStr == s & ph == k)]; en = [en, "stratum:" + s + ":" + phases(k)]; end %#ok<AGROW>
end
nStr = size(E, 2); [Eg, cells] = groupColumns(aFirst); nG = size(cells, 1);
if nG == 0, error('ttHier:group', 'no phase has animals of both groups of a pair'); end
en = [en, "group:" + pairs(cells(:, 1), 1)' + ":" + phases(cells(:, 2))];
% coefficients that carry the additional columns
cf = reshape(string(og.coefficients), 1, []);
if isempty(cf), cf = M.names(M.names == "intercept" | endsWith(M.names, "1") & (startsWith(M.names, "logLick") | startsWith(M.names, "reward")) | startsWith(M.names, "preCue_")); end
[okc, gi] = ismember(cf, M.names); if ~all(okc), error('ttHier:group', 'unknown coefficient %s', cf(find(~okc, 1))); end
F0 = M.F; M.F = [F0, E, Eg]; M.fixedNames = [M.fixedNames, en]; pp = size(M.F, 2); mask = true(d, pp); mask(:, p0 + 1:end) = false; mask(gi, p0 + 1:end) = true; M.mask = mask;
if rank(M.F) < pp, error('ttHier:group', 'the session-level fixed effects with the stratum and group columns are linearly dependent'); end
init = []; if og.warmStart, init = fit.state; end
if ~og.refit, init = fit.state; o.maxIter = 0; end
if o.verbose, fprintf('ttHierGroupTest: %d pairs, %d stratum x phase and %d group x phase columns, %d coefficients, %d free fixed effects\n', nPair, nStr, nG, numel(gi), nnz(mask)); end
R = hierEM(M, o, init); post = R.post; beta = post.beta; Vb = post.Vb; se = sqrt(diag(Vb)); gcol = p0 + nStr + (1:nG); bi = @(j, c) (j - 1) * pp + c;
% effects
nE = nG * numel(gi); eIdx = zeros(nE, 1); ePair = zeros(nE, 1); ePh = zeros(nE, 1); eCo = zeros(nE, 1); cnt = zeros(nE, 4); r = 0;
for c = 1:nG
    k = cells(c, 1); inCell = sPair == k & ph == cells(c, 2); fa = aFirst(sesAn);
    n4 = [numel(unique(sesAn(inCell & fa))), numel(unique(sesAn(inCell & ~fa))), sum(inCell & fa), sum(inCell & ~fa)];
    for j = gi, r = r + 1; eIdx(r) = bi(j, gcol(c)); ePair(r) = k; ePh(r) = cells(c, 2); eCo(r) = j; cnt(r, :) = n4; end
end
est = beta(eIdx); ses_ = se(eIdx); z = est ./ ses_;
eff = table(pairs(ePair, 1), pairs(ePair, 2), pStr(ePair), phases(ePh)', M.names(eCo)', est, ses_, est - 1.96 * ses_, est + 1.96 * ses_, z, erfc(abs(z) / sqrt(2)), cnt(:, 1), cnt(:, 2), cnt(:, 3), cnt(:, 4), ...
    'VariableNames', {'groupA', 'groupB', 'stratum', 'phase', 'coef', 'estimate', 'se', 'lo95', 'hi95', 'z', 'pWald', 'nAnimalsA', 'nAnimalsB', 'nSessionsA', 'nSessionsB'});
% joint tests: index sets over the entries of beta
tst = struct('pair', {}, 'coef', {}, 'phase', {}, 'ix', {});
for k = 1:nPair
    cs = find(cells(:, 1) == k)'; if isempty(cs), continue; end
    tst(end + 1) = struct('pair', k, 'coef', "all", 'phase', "all", 'ix', reshape(bi(gi', gcol(cs)), [], 1)); %#ok<AGROW>
    for j = gi, tst(end + 1) = struct('pair', k, 'coef', M.names(j), 'phase', "all", 'ix', reshape(bi(j, gcol(cs)), [], 1)); end %#ok<AGROW>
    for c = cs, tst(end + 1) = struct('pair', k, 'coef', "all", 'phase', phases(cells(c, 2)), 'ix', reshape(bi(gi, gcol(c)), [], 1)); end %#ok<AGROW>
end
wald = @(b, V) arrayfun(@(t) b(t.ix)' * (V(t.ix, t.ix) \ b(t.ix)), tst); obs = wald(beta, Vb); df = arrayfun(@(t) numel(t.ix), tst);
% permutation over the animals of each pair, row weights and variance components fixed
if svPhase(R.Sv), Pv = 1 ./ R.Sv(ph, :)'; else, Pv = repmat(1 ./ R.Sv', 1, S); end
pre = struct('Minv', post.Minv, 'Lam', post.Lam, 'h', post.h, 'La', post.La, 'Ha', post.Ha, 'Ka', post.Ka); rs = RandStream('mt19937ar', 'Seed', og.seed); nPerm = og.nPerm; lab = [];
if ~isempty(og.permLabels)
    [okl, ll] = ismember(animals(aPair > 0), string(og.permLabels.animal)); if ~all(okl), error('ttHier:group', '''permLabels'' lacks animal %s', animals(find(aPair > 0 & ~ismember(animals, string(og.permLabels.animal)), 1))); end
    lab = logical(og.permLabels.isFirst(ll, :)); nPerm = size(lab, 2);
end
ps = nan(nPerm, numel(tst)); pb = nan(nPerm, nE); kept = false(nPerm, 1); t0 = tic;
for it = 1:nPerm
    af = aFirst;
    if isempty(lab), for k = 1:nPair, j = find(aPair == k); af(j) = af(j(randperm(rs, numel(j)))); end, else, af(aPair > 0) = lab(:, it); end
    [Ep, cp] = groupColumns(af); if ~isequal(cp, cells), continue; end
    q = hierPosterior(R.A, R.b, Pv, R.Su, [F0, E, Ep], M.sesAnimal, M.nA, mask, pre, true); ps(it, :) = wald(q.beta, q.Vb); pb(it, :) = q.beta(eIdx)'; kept(it) = true;
    if o.verbose && mod(it, 100) == 0, fprintf('  permutation %d of %d (%.0f s)\n', it, nPerm, toc(t0)); end
end
ps = ps(kept, :); pb = pb(kept, :); nK = sum(kept);
eff.sdPerm = std(pb, 0, 1)'; eff.pPerm = (1 + sum(abs(pb) >= abs(est'), 1)') / (1 + nK); eff.nPerm = repmat(nK, nE, 1);
tp = [tst.pair]'; tests = table(pairs(tp, 1), pairs(tp, 2), [tst.coef]', [tst.phase]', obs(:), df(:), chi2cdf(obs(:), df(:), 'upper'), (1 + sum(ps >= obs(:)', 1)') / (1 + nK), repmat(nK, numel(tst), 1), ...
    'VariableNames', {'groupA', 'groupB', 'coef', 'phase', 'chi2', 'df', 'pWald', 'pPerm', 'nPerm'});
G = struct('effects', eff, 'tests', tests, 'fit', hierPack(M, R, o), 'pairs', pairs, 'coefficients', cf, 'options', rmfield(og, 'permLabels'));
if o.verbose, disp(tests(tests.coef == "all" & tests.phase == "all", :)); end
    function [Ec, cl] = groupColumns(first)
        % indicator of the sessions of the first group per pair and phase with animals of both groups
        Ec = zeros(S, 0); cl = zeros(0, 2); sf = first(sesAn);
        for kk = 1:nPair
            for q_ = 1:nP
                c_ = sPair == kk & ph == q_; if ~any(c_ & sf) || ~any(c_ & ~sf), continue; end
                Ec = [Ec, double(c_ & sf)]; cl = [cl; kk, q_]; %#ok<AGROW>
            end
        end
    end
end
function tf = svPhase(Sv)
tf = size(Sv, 1) > 1;
end
