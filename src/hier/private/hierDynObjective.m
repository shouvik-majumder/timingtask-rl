function [f, g, V] = hierDynObjective(th, C)
%HIERDYNOBJECTIVE  Objective of the dynamic hierarchical regression and its gradient.
%
%   [f, g, V] = hierDynObjective(th, C)
%
%   th: parameter vector, in the order free entries of beta (vec of B'), log Sv (nSv x d, column
%   order), log q (per phase), then the scale effects g, ga, gs, h, ha, hs, k, ka, ks that are
%   present (C.idx holds the positions). C: constants of ttHierDyn (design groups, F, prior pieces
%   cs, Gam, K, tau, nFit).
%   f = [-(sum over fitting rows of the log predictive density of log lick time) + sum of e^2 /
%   (2 tau_e) over the unit and session scale effects] / nFit.
%   V: per-session filter inputs m0 (d x S), P0 (d x d x S), q, s2, lpi, l1pi, llam (1 x S).
d = C.d; p = C.p; S = C.S; ix = C.idx; ph = C.ph; an = C.an; nA = C.nA;
beta = zeros(d * p, 1); beta(C.free) = th(ix.beta); Sv = exp(reshape(th(ix.logSv), [], d)); q = exp(th(ix.logq));
lev = @(k) get(th, ix, k, an, nA); ls = th(ix.g(ph)) + lev("ga") + th(ix.gs); lp = th(ix.h(ph)) + lev("ha") + ses(th, ix, "hs", S); ll = th(ix.k(ph)) + lev("ka") + ses(th, ix, "ks", S);
m0 = reshape(beta, p, d)' * C.F' + C.cs - reshape(C.Gam * beta, d, S);
P0 = reshape(C.K, d * d, S); dg = (1:d+1:d*d)'; if size(Sv, 1) > 1, P0(dg, :) = P0(dg, :) + Sv(ph, :)'; else, P0(dg, :) = P0(dg, :) + Sv'; end, P0 = reshape(P0, d, d, S);
sp = @(x) max(x, 0) + log1p(exp(-abs(x))); w = 1 ./ (1 + exp(-lp));
V = struct('m0', m0, 'P0', P0, 'q', q(ph)', 's2', exp(2 * ls)', 'lpi', -sp(-lp)', 'l1pi', -sp(lp)', 'llam', ll');
if nargout < 2, mode = "loss"; else, mode = "grad"; end
tot = 0; gm = zeros(d, S); gP = zeros(d, S); gq = zeros(1, S); gs2 = gq; glpi = gq; gl1 = gq; gll = gq;
for i = 1:numel(C.bk)
    j = C.bk(i).ses; [t, G] = hierFilter(C.bk(i), m0(:, j), P0(:, :, j), V.q(j), V.s2(j), V.lpi(j), V.l1pi(j), V.llam(j), mode); tot = tot + t;
    if mode == "grad", gm(:, j) = G.m0; gP(:, j) = G.P0; gq(j) = G.q; gs2(j) = G.s2; glpi(j) = G.lpi; gl1(j) = G.l1pi; gll(j) = G.llam; end
end
pen = 0; g = zeros(numel(th), 1);
for e = C.pen, pen = pen + sum(th(ix.(e.name)).^2) / (2 * e.tau); g(ix.(e.name)) = th(ix.(e.name)) / e.tau; end
f = (-tot + pen) / C.nFit; if nargout < 2, return; end
gb = reshape(C.F' * gm', d * p, 1) - C.Gam' * gm(:); g(ix.beta) = g(ix.beta) - gb(C.free);
nSv = size(Sv, 1);
if nSv > 1, gS = gP' .* Sv(ph, :); a = zeros(nSv, d); for k = 1:d, a(:, k) = accumarray(ph, gS(:, k), [nSv 1]); end, else, a = sum(gP, 2)' .* Sv; end
g(ix.logSv) = g(ix.logSv) - a(:); g(ix.logq) = g(ix.logq) - accumarray(ph, (gq .* V.q)', [numel(q) 1]);
gls = (gs2 .* 2 .* V.s2)'; glp = (glpi' .* (1 - w) - gl1' .* w); gl = gll';
g = add(g, ix, "g", "ga", "gs", gls, ph, an, nA); g = add(g, ix, "h", "ha", "hs", glp, ph, an, nA); g = add(g, ix, "k", "ka", "ks", gl, ph, an, nA); g = g / C.nFit;
end
function u = get(th, ix, k, an, nA)
if nA > 0, u = th(ix.(k)(an)); else, u = 0; end
end
function u = ses(th, ix, k, S)
if isempty(ix.(k)), u = zeros(S, 1); else, u = th(ix.(k)); end
end
function g = add(g, ix, a, u, e, v, ph, an, nA)
g(ix.(a)) = g(ix.(a)) - accumarray(ph, v, [numel(ix.(a)) 1]);
if nA > 0, g(ix.(u)) = g(ix.(u)) - accumarray(an, v, [nA 1]); end
if ~isempty(ix.(e)), g(ix.(e)) = g(ix.(e)) - v; end
end
