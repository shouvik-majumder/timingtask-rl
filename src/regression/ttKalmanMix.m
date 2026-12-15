function K = ttKalmanMix(y, X, v, b0, p0, s2, w0, r0, tsec, nW, nR, keepP)
%TTKALMANMIX  Filter for a regression with random-walk coefficients and a log-normal + exponential observation model.
%
%   K = ttKalmanMix(y, X, v, b0, p0, s2, w0, r0, tsec)
%   K = ttKalmanMix(y, X, v, b0, p0, s2, w0, r0, tsec, nW, nR)
%   K = ttKalmanMix(y, X, v, b0, p0, s2, w0, r0, tsec, nW, nR, true)     also the coefficient covariances
%
%   Model, trial t = 1..n, d regressors, y = log lick time, tsec = lick time (s):
%     with probability 1 - w_t:  y_t = X(t,:) * b_t + e_t,  e_t ~ N(0, s2)      (log-normal component)
%     with probability w_t:      tsec_t ~ Exponential(rate r_t)                   (exponential component)
%     b_t = b_(t-1) + step,  step ~ N(0, s2 * diag(v)),  b_0 ~ N(b0, s2 * diag(p0))
%   w0 is a scalar or an n-vector, r0 a scalar (1/s).
%   The posterior of b_t given y_1..y_t is a two-term mixture (updated with probability q_t,
%   unchanged with probability 1 - q_t, q_t = posterior probability of the log-normal component). It
%   is replaced by the normal distribution with the same mean and covariance (assumed-density
%   filtering, Harrison and Stevens, 1976):
%     b <- b + q g e,   P <- P - q g x'P + q (1 - q) (g e)(g e)' / s2,   g = P x / f.
%   nW, nR (default Inf): prior counts for updating the weight and the rate within the series from
%   the earlier trials. With a = sum of (1 - q) and N = number of earlier observed trials,
%     w_t = (nW w0_t + a) / (nW + N),   r_t = (nR + a) / (nR / r0 + sum of (1 - q) tsec).
%   Inf keeps w_t = w0_t and r_t = r0.
%   Trials with y = NaN are predicted and not used for updating.
%   K.pred   n x 1, X(t,:) * E[b_t | y_1..y_(t-1)], the log median of the log-normal component
%   K.f      n x 1, variance of the log-normal component's prediction error divided by s2
%   K.e      n x 1, y - pred
%   K.lp     n x 1, log predictive density of y_t (log scale). Subtract y_t for the density in seconds.
%   K.ll, K.n   sum of lp and count over observed trials
%   K.w, K.rate n x 1, weight and rate of the exponential component before the trial
%   K.q      n x 1, posterior probability of the log-normal component
%   K.bPred, K.bFilt as in ttKalman.
%   K.PPred, K.PFilt  d x d x n, covariance of b_t divided by s2 before and after the update of trial t
%            (keepP true). ttKalmanSmooth takes these fields.
if nargin < 10, nW = Inf; end, if nargin < 11, nR = Inf; end, if nargin < 12, keepP = false; end
[n, d] = size(X); v = v(:); b = b0(:); if isscalar(p0), p0 = p0 * ones(d, 1); end, if isscalar(w0), w0 = w0 * ones(n, 1); end
P = diag(p0(:)); Q = diag(v); pred = nan(n, 1); f = nan(n, 1); e = nan(n, 1); lp = nan(n, 1); q = nan(n, 1); w = nan(n, 1); rate = nan(n, 1); bPred = nan(n, d); bFilt = nan(n, d);
c = -0.5 * log(2 * pi * s2); a = 0; N = 0; st = 0; fw = isinf(nW); fr = isinf(nR); if keepP, PP = zeros(d, d, n); PF = zeros(d, d, n); end
for t = 1:n
    P = P + Q; x = X(t, :)'; Px = P * x; ft = x' * Px + 1; pt = x' * b; pred(t) = pt; f(t) = ft; bPred(t, :) = b'; if keepP, PP(:, :, t) = P; end
    if fw, wt = w0(t); else, wt = (nW * w0(t) + a) / (nW + N); end
    if fr, rt = r0; else, rt = (nR + a) / (nR / r0 + st); end
    w(t) = wt; rate(t) = rt;
    if ~isnan(y(t))
        et = y(t) - pt; e(t) = et; a1 = log1p(-wt) + c - 0.5 * log(ft) - 0.5 * et^2 / (s2 * ft); a2 = log(wt) + log(rt) + y(t) - rt * tsec(t);
        m = max(a1, a2); l = m + log(exp(a1 - m) + exp(a2 - m)); lp(t) = l; qt = exp(a1 - l); q(t) = qt;
        g = Px / ft; dl = g * et; b = b + qt * dl; P = P - qt * (g * Px') + qt * (1 - qt) * (dl * dl') / s2; P = (P + P') / 2;
        a = a + 1 - qt; N = N + 1; st = st + (1 - qt) * tsec(t);
    end
    bFilt(t, :) = b'; if keepP, PF(:, :, t) = P; end
end
ok = ~isnan(e);
K = struct('pred', pred, 'f', f, 'e', e, 'lp', lp, 'll', sum(lp(ok)), 'n', sum(ok), 'w', w, 'rate', rate, 'q', q, 'bPred', bPred, 'bFilt', bFilt);
if keepP, K.PPred = PP; K.PFilt = PF; end
end
