function nFit = wrapNFit(n)
%WRAPNFIT  Number of leading fitted trials that enter a fit on the first 70 % of a session.
%
%   nFit = wrapNFit(n)
%
%   n is the number of fitted trials. nFit = max(23, round(0.7 n)), the trials before the first
%   scored trial of the last 30 % in ttRegFitSessions and ttStaticRegFit.
nFit = max(23, round(0.7 * n));
end
