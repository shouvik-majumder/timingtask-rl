function m = hierMixMedian(mu, sd, w, r)
%HIERMIXMEDIAN  Median of (1 - w) LogNormal(mu, sd^2) + w Exponential(r), by bisection on log time.
%
%   m = hierMixMedian(mu, sd, w, r)
%
%   60 bisection steps on [-12, 6] log s. m in s.
lo = -12 * ones(size(mu)); hi = 6 * ones(size(mu));
for it = 1:60
    c = (lo + hi) / 2; F = (1 - w) .* 0.5 .* erfc(-(c - mu) ./ (sd * sqrt(2))) + w .* (-expm1(-r .* exp(c))); up = F < 0.5; lo(up) = c(up); hi(~up) = c(~up);
end
m = exp((lo + hi) / 2);
end
