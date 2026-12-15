function names = wrapCovAvail(q)
%WRAPCOVAVAIL  Covariate columns of a trial table that carry information on the given trials.
%
%   names = wrapCovAvail(q)
%
%   A column preCue_<name> is available when it has at least 10 finite values on the rows of q and
%   these values are not all equal.
v = string(q.Properties.VariableNames); v = v(startsWith(v, "preCue_")); names = strings(1, 0);
for c = v, x = double(q.(c)); x = x(isfinite(x)); if numel(x) >= 10 && max(x) > min(x), names(end+1) = c; end, end %#ok<AGROW>
end
