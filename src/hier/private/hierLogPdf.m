function lp = hierLogPdf(y, tsec, m, v, sig, w, lam, noise)
%HIERLOGPDF  Log predictive density of log lick time.
%
%   lp = hierLogPdf(y, tsec, m, v, sig, w, lam, noise)
%
%   "mix": log[(1 - w) N(y; m, sig^2 + v) + w lam exp(y - lam tsec)], w the exponential weight.
%   "t":   log density of m + sqrt(sig^2 + v) e, e ~ Student t with w degrees of freedom.
%   Subtract y for the density of lick time in s.
if noise == "mix"
    s2 = sig.^2 + v; a1 = log1p(-w) - 0.5 * log(2 * pi) - 0.5 * log(s2) - 0.5 * (y - m).^2 ./ s2; a2 = log(w) + log(lam) + y - lam .* tsec;
    mx = max(a1, a2); lp = mx + log(exp(a1 - mx) + exp(a2 - mx));
else
    sc = sqrt(sig.^2 + v); lp = gammaln((w + 1) / 2) - gammaln(w / 2) - 0.5 * log(w * pi) - log(sc) - (w + 1) / 2 .* log1p(((y - m) ./ sc).^2 ./ w);
end
end
