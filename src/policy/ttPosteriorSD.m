function [sd, atBound] = ttPosteriorSD(theta, B, model, prior, varargin)
%TTPOSTERIORSD  Posterior SD of the parameters of a policy model at the MAP estimate (Laplace approximation).
%
%   [sd, atBound] = ttPosteriorSD(theta, B, model, prior)
%   [sd, atBound] = ttPosteriorSD(theta, B, model, prior, 'llMask', mask, 'step', 1e-4)
%
%   The negative log posterior is f(theta) = -sum(log p(tau_t)) + 0.5 * sum(prior.w .* (theta - prior.mu).^2)
%   over the trials in llMask (all trials by default). Its Hessian H at theta is computed by central
%   finite differences with step h_j = step * max(1, |theta_j|), over the parameters that lie more
%   than 2 h_j away from both bounds. sd is the square root of the diagonal of the inverse of H.
%   Parameters within 2 h_j of a bound are left out of H and have sd NaN and atBound true. The SD is
%   conditional on the prior and on the parameters at a bound. When H is not positive definite the
%   pseudo-inverse is used and non-positive diagonal entries give NaN.
p = inputParser; p.addParameter('llMask', [], @(x) islogical(x) || isempty(x)); p.addParameter('step', 1e-4, @isnumeric); p.parse(varargin{:}); o = p.Results;
theta = theta(:); n = numel(theta); sd = nan(n, 1); atBound = true(n, 1); if any(~isfinite(theta)), return; end
if isfield(model, 'nCov') && model.nCov > 0 && ~(isfield(B, 'C') && ~isempty(B.C)), B.C = ttCovariateMatrix(B, model.cov, o.llMask); end
opt = struct('llMask', o.llMask); mu = prior.mu(:); w = prior.w(:); lb = model.lb(:); ub = model.ub(:);
h = o.step * max(1, abs(theta)); free = (theta - lb > 2 * h) & (ub - theta > 2 * h); id = find(free); m = numel(id); atBound = ~free;
H = zeros(m); f0 = nlp(theta);
for a = 1:m
    i = id(a); ei = zeros(n, 1); ei(i) = h(i);
    H(a, a) = (nlp(theta + ei) - 2 * f0 + nlp(theta - ei)) / h(i)^2;
    for b = a + 1:m
        j = id(b); ej = zeros(n, 1); ej(j) = h(j);
        H(a, b) = (nlp(theta + ei + ej) - nlp(theta + ei - ej) - nlp(theta - ei + ej) + nlp(theta - ei - ej)) / (4 * h(i) * h(j)); H(b, a) = H(a, b);
    end
end
[Rc, q] = chol(H);
if q == 0, Ri = Rc \ eye(m); sd(id) = sqrt(sum(Ri.^2, 2)); else, d = diag(pinv(H)); d(d <= 0) = NaN; sd(id) = sqrt(d); end
    function v = nlp(th)
        fwd = ttForward(th, B, model, opt); v = -fwd.totalLogLik + 0.5 * sum(w .* (th - mu).^2); if ~isfinite(v), v = 1e12; end
    end
end
