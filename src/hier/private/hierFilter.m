function [tot, G, pr] = hierFilter(bk, m0, P0, q, s2, lpi, l1pi, llam, mode)
%HIERFILTER  Two-component assumed-density filter with a random-walk intercept, run over a group of sessions in parallel.
%
%   tot = hierFilter(bk, m0, P0, q, s2, lpi, l1pi, llam, "loss")
%   [tot, G] = hierFilter(bk, m0, P0, q, s2, lpi, l1pi, llam, "grad")
%   [tot, ~, pr] = hierFilter(bk, m0, P0, q, s2, lpi, l1pi, llam, "predict")
%
%   bk: one element of hierBuckets. Per session (columns): m0 (d x Sb) and P0 (d x d x Sb) mean and
%   covariance of the coefficients before the first row, q step variance of the intercept, s2
%   variance of the log-normal component, lpi = log pi, l1pi = log(1 - pi), llam = log lambda.
%   Step, row t (x regressors, y log lick time, ts lick time in s):
%     P <- P + q E11,  u = P x,  f = x' u + s2,  e = y - x' b
%     a1 = log(1 - pi) + log N(e; 0, f),  a2 = log pi + log lambda + y - lambda ts
%     l = log(exp(a1) + exp(a2))  (log predictive density of y),  r = exp(a1 - l)
%     b <- b + (r e / f) u,  P <- P - [r / f - r (1 - r) e^2 / f^2] u u'
%   which equals b + r g e and P - r g x' P + r (1 - r) (g e)(g e)' with g = P x / f. Every row of a
%   session updates the state. tot is the sum of l over the fitting rows.
%   "grad": G holds the derivatives of tot with respect to m0, the diagonal of P0 (G.P0, d x Sb),
%   q, s2, lpi, l1pi and llam, by the adjoint recursion of the step (reverse order over rows). The
%   adjoint of P is kept symmetric, which leaves the derivatives along symmetric perturbations
%   unchanged.
%   "predict": pr.mu (x' b before the update), pr.f, pr.l, pr.r, pr.bias (intercept before the
%   update) and pr.biasVar, all T x Sb, and pr.bEnd, pr.vEnd (d x Sb): mean and variance of the
%   coefficients after the last fitting row of each session (m0 and diag P0 without one).
[d, S, T] = size(bk.X); c = 0.5 * log(2 * pi); b = m0; P = P0; lam = exp(llam); tot = 0; G = []; pr = []; grad = mode == "grad"; pred = mode == "predict"; Tn = bk.last; if pred, Tn = T; end
if grad, U = zeros(d, S, Tn); E = zeros(Tn, S); Fv = E; Rr = E; end
if pred
    z = nan(T, S); pr = struct('mu', z, 'f', z, 'l', z, 'r', z, 'bias', z, 'biasVar', z, 'bEnd', m0, 'vEnd', zeros(d, S)); Pd = reshape(P0, d * d, S); pr.vEnd = Pd(1:d+1:end, :);
end
for t = 1:Tn
    om = bk.om(t, :); y = bk.y(t, :); P(1, 1, :) = P(1, 1, :) + reshape(q .* om, 1, 1, S);
    x = bk.X(:, :, t); u = reshape(pagemtimes(P, reshape(x, d, 1, S)), d, S); f = sum(x .* u, 1) + s2; mu = sum(x .* b, 1); e = y - mu;
    a1 = l1pi - c - 0.5 * log(f) - 0.5 * e.^2 ./ f; a2 = lpi + llam + y - lam .* bk.ts(t, :); mx = max(a1, a2); l = mx + log(exp(a1 - mx) + exp(a2 - mx)); r = exp(a1 - l) .* om;
    tot = tot + sum(l .* bk.lm(t, :));
    if pred, pr.mu(t, :) = mu; pr.f(t, :) = f; pr.l(t, :) = l; pr.r(t, :) = r; pr.bias(t, :) = b(1, :); pr.biasVar(t, :) = reshape(P(1, 1, :), 1, S); end
    al = r .* e ./ f; ka = r ./ f - r .* (1 - r) .* e.^2 ./ f.^2;
    b = b + al .* u; P = P - reshape(ka, 1, 1, S) .* (reshape(u, d, 1, S) .* reshape(u, 1, d, S));
    if grad, U(:, :, t) = u; E(t, :) = e; Fv(t, :) = f; Rr(t, :) = r; end
    if pred, j = bk.tEnd == t; if any(j), pr.bEnd(:, j) = b(:, j); Pd = reshape(P, d * d, S); pr.vEnd(:, j) = Pd(1:d+1:end, j); end, end
end
if ~grad, return; end
bb = zeros(d, S); PP = zeros(d, d, S); gq = zeros(1, S); gs2 = gq; glpi = gq; gl1pi = gq; gllam = gq;
for t = Tn:-1:1
    u = U(:, :, t); e = E(t, :); f = Fv(t, :); r = Rr(t, :); x = bk.X(:, :, t); lm = bk.lm(t, :); dr = r .* (1 - r);
    al = r .* e ./ f; ka = r ./ f - dr .* e.^2 ./ f.^2; w = reshape(pagemtimes(PP, reshape(u, d, 1, S)), d, S);
    alb = sum(u .* bb, 1); kab = -sum(u .* w, 1); ub = al .* bb - 2 * ka .* w;
    rb = alb .* e ./ f + kab .* (1 ./ f - (1 - 2 * r) .* e.^2 ./ f.^2); eb = alb .* r ./ f - kab .* 2 .* dr .* e ./ f.^2; fb = -alb .* r .* e ./ f.^2 + kab .* (-r ./ f.^2 + 2 * dr .* e.^2 ./ f.^3);
    a1b = lm .* r + rb .* dr; a2b = lm .* (1 - r) - rb .* dr;
    gl1pi = gl1pi + a1b; glpi = glpi + a2b; gllam = gllam + a2b .* (1 - lam .* bk.ts(t, :));
    fb = fb + a1b .* (-0.5 ./ f + 0.5 * e.^2 ./ f.^2); eb = eb - a1b .* e ./ f;
    bb = bb - eb .* x; ub = ub + fb .* x; gs2 = gs2 + fb;
    PP = PP + 0.5 * (reshape(ub, d, 1, S) .* reshape(x, 1, d, S) + reshape(x, d, 1, S) .* reshape(ub, 1, d, S));
    gq = gq + reshape(PP(1, 1, :), 1, S) .* bk.om(t, :);
end
Pd = reshape(PP, d * d, S); G = struct('m0', bb, 'P0', Pd(1:d+1:end, :), 'q', gq, 's2', gs2, 'lpi', glpi, 'l1pi', gl1pi, 'llam', gllam);
end
