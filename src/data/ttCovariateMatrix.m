function [C, mu, Z] = ttCovariateMatrix(B, use, rows)
%TTCOVARIATEMATRIX  Transformed and centred covariates of one session, one column per covariate.
%
%   [C, mu, Z] = ttCovariateMatrix(B, use)
%   [C, mu, Z] = ttCovariateMatrix(B, use, rows)
%
%   B     session structure with fields cov (n x K raw covariate values) and covNames (K column
%         names), as from ttSessionBlocks, or a trial table that holds the columns
%   use   column names or a set name of ttCovariateNames
%   rows  trials over which the mean of each column is taken (index or logical). Default: all.
%   Transform of column c:
%     durations (preCue_tSession, preCue_cueInterval, preCue_stopLickPeriod, preCue_stopLickTimer,
%     preCue_sinceLastLick, preCue_preSample, preCue_itiDuration, s)    z = log(c), undefined for c <= 0
%     counts and rate (preCue_nLicks, preCue_itiLicks, preCue_itiLickRate)   z = log(1 + c)
%     any other column                                                      z = c
%   C = z - mu with mu the mean of z over the defined values of the rows (0 when none is defined).
%   Undefined values of C are set to 0, the session mean. A coefficient on a column of C is in
%   units of the response per log unit of the covariate.
%   Z is the transformed matrix before centring (NaN where undefined).
use = ttCovariateNames(use); k = numel(use);
if istable(B)
    n = height(B); miss = use(~ismember(use, string(B.Properties.VariableNames)));
    if ~isempty(miss), error('ttCovariateMatrix:missing', 'covariate %s is absent from the trial table', miss(1)); end
    X = zeros(n, k); for j = 1:k, X(:, j) = double(B.(use(j))); end
else
    if ~isfield(B, 'cov') || ~isfield(B, 'covNames'), error('ttCovariateMatrix:missing', 'the session structure has no covariates (fields cov, covNames)'); end
    [tf, loc] = ismember(use, string(B.covNames));
    if ~all(tf), error('ttCovariateMatrix:missing', 'covariate %s is absent from the session structure', use(find(~tf, 1))); end
    X = double(B.cov(:, loc)); n = size(X, 1);
end
if nargin < 3 || isempty(rows), rows = true(n, 1); end
dur = "preCue_" + ["tSession", "cueInterval", "stopLickPeriod", "stopLickTimer", "sinceLastLick", "preSample", "itiDuration"]; cnt = "preCue_" + ["nLicks", "itiLicks", "itiLickRate"];
Z = X;
for j = 1:k
    if ismember(use(j), dur), v = X(:, j); z = nan(n, 1); z(v > 0) = log(v(v > 0)); Z(:, j) = z; elseif ismember(use(j), cnt), Z(:, j) = log1p(X(:, j)); end
end
Z(~isfinite(Z)) = NaN; mu = mean(Z(rows, :), 1, 'omitnan'); mu(isnan(mu)) = 0; if k == 0, mu = zeros(1, 0); end
C = Z - mu; C(isnan(C)) = 0;
end
