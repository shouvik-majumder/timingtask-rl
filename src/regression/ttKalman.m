function K = ttKalman(y, X, v, b0, p0, smooth)
%TTKALMAN  Kalman filter, and optional smoother, for a linear regression whose coefficients follow random walks.
%
%   K = ttKalman(y, X, v, b0, p0)
%   K = ttKalman(y, X, v, b0, p0, true)      also the fixed-interval (Rauch-Tung-Striebel) smoother
%
%   Model, trial t = 1..n, d regressors:
%     y_t = X(t,:) * b_t + e_t,          e_t ~ N(0, s2)
%     b_t = b_(t-1) + w_t,               w_t ~ N(0, s2 * diag(v))
%     b_0 ~ N(b0, s2 * diag(p0))
%   v(j) is the variance of the per-trial step of coefficient j relative to the observation noise
%   variance s2. v(j) = 0 gives a constant coefficient, and v = 0 for all j gives recursive least
%   squares. p0 is a scalar or a d-vector. Trials with y = NaN are predicted and not used to update
%   the coefficients.
%   K.pred   n x 1, X(t,:) * E[b_t | y_1..y_(t-1)], the prediction of trial t from earlier trials only
%   K.f      n x 1, variance of the prediction error divided by s2
%   K.e      n x 1, y - pred (NaN where y is NaN)
%   K.S1, K.S2, K.n   sum of log f, sum of e^2 / f and count over observed trials. For one or several
%            series with a common s2: s2 = sum(S2) / sum(n), and the log-likelihood maximised over s2
%            is -0.5 * (sum(S1) + N log s2 + N (1 + log 2 pi)), N = sum(n).
%   K.bPred  n x d, E[b_t | y_1..y_(t-1)].  K.bFilt  n x d, E[b_t | y_1..y_t].
%   K.bSmooth n x d, E[b_t | all y], and K.fit = sum(X .* bSmooth, 2), when smooth is true.
%   K.PPred, K.PFilt  d x d x n, covariance of b_t divided by s2 before and after the update of trial t,
%            when smooth is true.
if nargin < 6, smooth = false; end
[n, d] = size(X); v = v(:); b = b0(:); if isscalar(p0), p0 = p0 * ones(d, 1); end
P = diag(p0(:)); Q = diag(v); pred = nan(n, 1); f = nan(n, 1); e = nan(n, 1); bPred = nan(n, d); bFilt = nan(n, d);
if smooth, PP = zeros(d, d, n); PF = zeros(d, d, n); end
for t = 1:n
    P = P + Q; x = X(t, :)'; Px = P * x; ft = x' * Px + 1; pt = x' * b; pred(t) = pt; f(t) = ft; bPred(t, :) = b';
    if smooth, PP(:, :, t) = P; end
    if ~isnan(y(t))
        et = y(t) - pt; e(t) = et; g = Px / ft; b = b + g * et; P = P - g * Px'; P = (P + P') / 2;
    end
    bFilt(t, :) = b'; if smooth, PF(:, :, t) = P; end
end
ok = ~isnan(e);
K = struct('pred', pred, 'f', f, 'e', e, 'S1', sum(log(f(ok))), 'S2', sum(e(ok).^2 ./ f(ok)), 'n', sum(ok), 'bPred', bPred, 'bFilt', bFilt);
if smooth
    bs = bFilt;
    for t = n-1:-1:1
        J = PF(:, :, t) / PP(:, :, t + 1); bs(t, :) = bFilt(t, :) + (J * (bs(t + 1, :)' - bPred(t + 1, :)'))';
    end
    K.bSmooth = bs; K.fit = sum(X .* bs, 2); K.PPred = PP; K.PFilt = PF;
end
end
