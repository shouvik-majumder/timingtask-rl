function [A, b] = hierStats(M, lam)
%HIERSTATS  Weighted cross-products of the regressors per session.
%
%   [A, b] = hierStats(M, lam)
%
%   A(:, :, s) = sum of lam_t x_t x_t' and b(:, s) = sum of lam_t x_t y_t over the rows of session s.
%   lam is N x 1 (precision weights, zero outside the fitting rows).
d = size(M.X, 2); S = M.nS; A = zeros(d, d, S); b = zeros(d, S);
for s = 1:S
    i = M.i0(s):M.i1(s); Xs = M.X(i, :); Xw = Xs .* lam(i); As = Xs' * Xw; A(:, :, s) = (As + As') / 2; b(:, s) = Xw' * M.y(i);
end
end
