function post = hierPosterior(A, b, Pv, Su, F, an, nA, mask, pre, lite)
%HIERPOSTERIOR  Joint Gaussian posterior of the fixed effects, the upper-level effects and the session effects.
%
%   post = hierPosterior(A, b, Pv, Su, F, an, nA, mask)
%   post = hierPosterior(A, b, Pv, Su, F, an, nA, mask, pre, lite)
%
%   Model of the coefficients of session s (d x 1): theta_s = B f_s + u_a(s) + v_s, B with a flat
%   prior, u_a ~ N(0, diag(Su)), v_s ~ N(0, diag(1 ./ Pv(:, s))). Each session contributes the
%   Gaussian likelihood exp(-theta' A_s theta / 2 + b_s' theta).
%     A      d x d x S,  b  d x S,  Pv  d x S,  Su  1 x d,  F  S x p,  an  S x 1 (unit of the upper
%            level, unused when nA = 0),  mask  d x p logical (false: entry of B fixed at 0)
%     pre    output of an earlier call with the same A, b, Pv, Su. Its factors are reused, so that
%            only the terms that depend on F are recomputed.
%     lite   true: return after beta and Vb
%   Nested Schur complements. v_s is integrated out per session, which leaves the precision
%   Lam_s = A_s - A_s (A_s + diag(Pv_s))^-1 A_s and the linear term h_s = diag(Pv_s) (A_s + diag(Pv_s))^-1 b_s
%   for c_s = B f_s + u_a. u_a is integrated out per unit, and B follows by generalised least
%   squares. E and Cov of u_a, v_s and theta_s follow by back-substitution given B at its estimate.
%   post.beta   vec of B' (index (j - 1) p + c for coefficient j and column c),  post.B  d x p
%   post.Vb     inverse of the marginal precision of beta (NaN at entries fixed at 0)
%   post.Eu, post.Ku   d x nA, d x d x nA
%   post.Eth, post.Cth, post.Ev, post.Cv   d x S, d x d x S
%   post.Lam, post.h, post.La, post.Ha, post.G (d x d p x nA), post.Minv, post.Ka
if nargin < 9, pre = []; end, if nargin < 10, lite = false; end
[d, S] = size(b); p = size(F, 2); up = nA > 0;
if isempty(pre)
    Mm = reshape(A, d * d, S); dg = (1:d+1:d*d)'; Mm(dg, :) = Mm(dg, :) + Pv; Minv = pageinv(reshape(Mm, d, d, S)); Minv = (Minv + pagetranspose(Minv)) / 2;
    Lam = A - pagemtimes(pagemtimes(A, Minv), A); Lam = (Lam + pagetranspose(Lam)) / 2;
    h = Pv .* reshape(pagemtimes(Minv, reshape(b, d, 1, S)), d, S); La = zeros(d, d, nA); Ha = zeros(d, nA); Ka = zeros(d, d, nA);
    if up
        for a = 1:nA, j = an == a; La(:, :, a) = sum(Lam(:, :, j), 3); Ha(:, a) = sum(h(:, j), 2); end
        Ka = pageinv(La + diag(1 ./ Su)); Ka = (Ka + pagetranspose(Ka)) / 2;
    end
else
    Minv = pre.Minv; Lam = pre.Lam; h = pre.h; La = pre.La; Ha = pre.Ha; Ka = pre.Ka;
end
LamR = reshape(Lam, d * d, S); FF = reshape(reshape(F, S, p, 1) .* reshape(F, S, 1, p), S, p * p);
Om = reshape(permute(reshape(LamR * FF, d, d, p, p), [3 1 4 2]), d * p, d * p); om = reshape(F' * h', d * p, 1); G = zeros(d, d * p, nA);
if up
    for a = 1:nA, j = an == a; G(:, :, a) = reshape(permute(reshape(LamR(:, j) * F(j, :), d, d, p), [1 3 2]), d, d * p); end
    Gm = reshape(permute(G, [1 3 2]), d * nA, d * p); KGm = reshape(permute(pagemtimes(Ka, G), [1 3 2]), d * nA, d * p);
    Om = Om - Gm' * KGm; om = om - KGm' * Ha(:);
end
Om = (Om + Om') / 2 + 1e-8 * eye(d * p);
ix = find(mask'); beta = zeros(d * p, 1); Vb = nan(d * p);
if numel(ix) == d * p, beta = Om \ om; Vb = inv(Om); else, Vs = inv(Om(ix, ix)); beta(ix) = Vs * om(ix); Vb(ix, ix) = Vs; end
B = reshape(beta, p, d)'; post = struct('beta', beta, 'B', B, 'Vb', Vb);
if lite, return; end
I = eye(d); Eu = zeros(d, nA); Ec = B * F';
if up, Eu = reshape(pagemtimes(Ka, reshape(Ha - reshape(pagemtimes(G, beta), d, nA), d, 1, nA)), d, nA); Ec = Ec + Eu(:, an); Kc = Ka(:, :, an); else, Kc = zeros(d, d, S); end
MP = Minv .* reshape(Pv, 1, d, S); Eth = reshape(pagemtimes(Minv, reshape(Pv .* Ec + b, d, 1, S)), d, S);
Cth = Minv + pagemtimes(pagemtimes(MP, Kc), 'none', MP, 'transpose'); Dm = MP - I; Cv = Minv + pagemtimes(pagemtimes(Dm, Kc), 'none', Dm, 'transpose');
post.Eu = Eu; post.Ku = Ka; post.Eth = Eth; post.Cth = (Cth + pagetranspose(Cth)) / 2; post.Ev = Eth - Ec; post.Cv = Cv;
post.Lam = Lam; post.h = h; post.La = La; post.Ha = Ha; post.G = G; post.Minv = Minv; post.Ka = Ka;
end
