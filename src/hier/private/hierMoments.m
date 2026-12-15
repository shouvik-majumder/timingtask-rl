function [m, v] = hierMoments(M, Eth, Cth)
%HIERMOMENTS  Mean and variance of the location of every row under the posterior of the session coefficients.
%
%   [m, v] = hierMoments(M, Eth, Cth)
%
%   m_t = x_t' E[theta_s], v_t = x_t' Cov(theta_s) x_t, with Eth d x S and Cth d x d x S.
N = numel(M.y); m = zeros(N, 1); v = zeros(N, 1);
for s = 1:M.nS
    i = M.i0(s):M.i1(s); Xs = M.X(i, :); m(i) = Xs * Eth(:, s); v(i) = sum((Xs * Cth(:, :, s)) .* Xs, 2);
end
end
