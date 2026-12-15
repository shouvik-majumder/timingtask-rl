function o = hierOptions(D, varargin)
%HIEROPTIONS  Options of the hierarchical regressions, with the regressor sets resolved against the dataset.
%
%   o = hierOptions(D, 'name', value, ...)
%
%   The names and defaults are those of ttHierFit. o.lags, o.preCue (column names) and o.within
%   hold the resolved regressor sets.
p = inputParser;
p.addParameter('regressors', "auto", @(x) ischar(x) || isstring(x)); p.addParameter('lags', 2, @(x) isnumeric(x) && isscalar(x) && x >= 0 && x == round(x));
p.addParameter('fixedEffects', "phase+session", @(x) ischar(x) || isstring(x)); p.addParameter('extraFixed', strings(1, 0), @(x) ischar(x) || isstring(x) || iscellstr(x));
p.addParameter('noise', "mix", @(x) ismember(string(x), ["mix", "t"])); p.addParameter('sessionVariance', "phase", @(x) ismember(string(x), ["phase", "pooled"]));
p.addParameter('scaleSessionEffects', true, @islogical); p.addParameter('upperLevel', "animal", @(x) ismember(string(x), ["animal", "animalPhase", "none"]));
p.addParameter('rows', [], @(x) isempty(x) || islogical(x) || ischar(x) || isstring(x)); p.addParameter('fitRows', [], @(x) isempty(x) || islogical(x) || ischar(x) || isstring(x));
p.addParameter('maxIter', 200, @isnumeric); p.addParameter('tol', 5e-4, @isnumeric); p.addParameter('init', [], @(x) isempty(x) || isstruct(x)); p.addParameter('verbose', true, @islogical);
p.parse(varargin{:}); o = p.Results;
o.regressors = string(o.regressors); o.fixedEffects = string(o.fixedEffects); o.noise = string(o.noise); o.sessionVariance = string(o.sessionVariance); o.upperLevel = string(o.upperLevel);
o.extraFixed = reshape(string(o.extraFixed), 1, []);
cov = "preCue_" + ["tSession", "cueInterval", "nLicks", "stopLickPeriod", "stopLickTimer", "sinceLastLick", "itiLicks", "itiDuration", "itiLickRate"];
present = ismember(cov, string(D.trials.Properties.VariableNames)); defined = present;
for j = find(present), defined(j) = any(isfinite(double(D.trials.(cov(j))))); end
if o.regressors == "auto", o.regressors = "history+within"; if all(defined), o.regressors = "history+preCue+within"; end, end
tok = strsplit(o.regressors, "+"); bad = setdiff(tok, ["history", "preCue", "within"]);
if ~isempty(bad), error('ttHier:regressors', 'unknown regressor set "%s" (history, preCue, within)', bad(1)); end
if ~ismember("history", tok), o.lags = 0; end
o.preCue = strings(1, 0);
if ismember("preCue", tok)
    if ~all(present), error('ttHier:covariates', 'D.trials has no column %s. The before-cue covariates need the columns %s.', cov(find(~present, 1)), strjoin(cov, ', ')); end
    if ~all(defined), error('ttHier:covariates', 'column %s of D.trials has no finite value. Use ''regressors'', "history+within".', cov(find(~defined, 1))); end
    o.preCue = cov;
end
o.within = ismember("within", tok);
tok = strsplit(o.fixedEffects, "+"); bad = setdiff(tok, ["constant", "phase", "session"]);
if ~isempty(bad), error('ttHier:fixedEffects', 'unknown fixed-effect term "%s" (constant, phase, session)', bad(1)); end
if sum(ismember(["constant", "phase"], tok)) ~= 1, error('ttHier:fixedEffects', 'fixedEffects holds exactly one of "constant" and "phase"'); end
end
