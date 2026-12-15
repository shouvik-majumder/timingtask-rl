function T = wrapShuffle(T, fit, mode, rs)
%WRAPSHUFFLE  Shuffled copy of the fitted trials of one session.
%
%   T = wrapShuffle(T, fit, mode, rs)
%
%   T     trial table of one session in trial order
%   fit   logical, the fitted trials. Other rows are returned unchanged.
%   mode  "all"         the trials (columns lickTime, outcome, rewarded, delay, moved together) are
%                       permuted over the fitted rows, and the covariate rows (columns preCue_<name>,
%                       moved together) are permuted by a second, independent permutation
%         "order"       the trials and their covariates are permuted together
%         "covariates"  the covariate rows are permuted and the trials stay in place
%   rs    RandStream
%   Every permutation keeps the marginal distribution of each column over the fitted trials.
%   trialNum and the other columns stay in place.
i = find(fit); n = numel(i); v = string(T.Properties.VariableNames);
tv = v(ismember(v, ["lickTime", "outcome", "rewarded", "delay"])); cv = v(startsWith(v, "preCue_"));
p1 = i(randperm(rs, n)); p2 = i(randperm(rs, n));
switch string(mode)
    case "all", T(i, tv) = T(p1, tv); if ~isempty(cv), T(i, cv) = T(p2, cv); end
    case "order", T(i, [tv, cv]) = T(p1, [tv, cv]);
    case "covariates", if ~isempty(cv), T(i, cv) = T(p2, cv); end
    otherwise, error('wrapShuffle:mode', 'shuffle %s not recognised (all, order, covariates)', mode);
end
end
