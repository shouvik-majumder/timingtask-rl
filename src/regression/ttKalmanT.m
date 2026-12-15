function K = ttKalmanT(y, X, v, b0, p0, s2, nu, keepP)
%TTKALMANT  Filter for a linear regression with random-walk coefficients and Student-t or Laplace observation noise.
%
%   K = ttKalmanT(y, X, v, b0, p0, s2, nu)
%   K = ttKalmanT(y, X, v, b0, p0, s2, nu, true)     also the coefficient covariances
%
%   Model, trial t = 1..n, d regressors:
%     y_t = X(t,:) * b_t + e_t,          e_t ~ Student t, nu degrees of freedom, scale sqrt(s2)
%     b_t = b_(t-1) + w_t,               w_t ~ N(0, s2 * diag(v))
%     b_0 ~ N(b0, s2 * diag(p0))
%   The t distribution is written as a normal distribution with variance s2 / w_t and a
%   gamma-distributed weight w_t. At every trial the weight is replaced by its expectation given the
%   prediction error, w_t = (nu + 1) / (nu + e_t^2 / (s2 f_t)), and the coefficients are updated with
%   observation variance s2 / w_t (Meinhold and Singpurwalla, 1989). The filter is approximate. A
%   trial far from the prediction receives a small weight and moves the coefficients little.
%   nu -> Inf gives ttKalman.
%   nu = 0 selects Laplace noise with variance s2: predictive density Laplace with scale
%   sqrt(s2 f_t / 2), weight w_t = sqrt(2 s2 f_t) / |e_t|, limited to 10.
%   Trials with y = NaN are predicted and not used to update the coefficients.
%   K.pred   n x 1, X(t,:) * E[b_t | y_1..y_(t-1)]
%   K.f      n x 1, squared scale of the prediction error divided by s2
%   K.e      n x 1, y - pred
%   K.lp     n x 1, log predictive density of y_t (Student t with scale sqrt(s2 f_t))
%   K.ll     sum of lp over observed trials.  K.n  number of observed trials.
%   K.w      n x 1, weights.  K.bPred, K.bFilt as in ttKalman.
%   K.PPred, K.PFilt  d x d x n, covariance of b_t divided by s2 before and after the update of trial t
%            (keepP true), computed with the weights held fixed.
if nargin < 8, keepP = false; end
[n, d] = size(X); v = v(:); b = b0(:); if isscalar(p0), p0 = p0 * ones(d, 1); end, if keepP, PP = zeros(d, d, n); PF = zeros(d, d, n); end
P = diag(p0(:)); Q = diag(v); pred = nan(n, 1); f = nan(n, 1); e = nan(n, 1); lp = nan(n, 1); w = nan(n, 1); bPred = nan(n, d); bFilt = nan(n, d);
lap = nu == 0; if lap, c = -log(2 * sqrt(s2 / 2)); else, c = gammaln((nu + 1) / 2) - gammaln(nu / 2) - 0.5 * log(nu * pi * s2); end
for t = 1:n
    P = P + Q; x = X(t, :)'; Px = P * x; f0 = x' * Px; pt = x' * b; pred(t) = pt; f(t) = f0 + 1; bPred(t, :) = b'; if keepP, PP(:, :, t) = P; end
    if ~isnan(y(t))
        et = y(t) - pt; e(t) = et; u = et^2 / (s2 * (f0 + 1));
        if lap, lp(t) = c - 0.5 * log(f0 + 1) - sqrt(2 * u); wt = min(10, sqrt(2 / max(u, 1e-12))); else, lp(t) = c - 0.5 * log(f0 + 1) - (nu + 1) / 2 * log1p(u / nu); wt = (nu + 1) / (nu + u); end
        w(t) = wt; g = Px / (f0 + 1 / wt); b = b + g * et; P = P - g * Px'; P = (P + P') / 2;
    end
    bFilt(t, :) = b'; if keepP, PF(:, :, t) = P; end
end
ok = ~isnan(e);
K = struct('pred', pred, 'f', f, 'e', e, 'lp', lp, 'll', sum(lp(ok)), 'n', sum(ok), 'w', w, 'bPred', bPred, 'bFilt', bFilt);
if keepP, K.PPred = PP; K.PFilt = PF; end
end
