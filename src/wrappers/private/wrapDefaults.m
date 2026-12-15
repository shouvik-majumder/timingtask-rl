function M = wrapDefaults(o, given, covAvail)
%WRAPDEFAULTS  Model lists of the session wrappers from the preset, the explicit lists and the available covariates.
%
%   M = wrapDefaults(o, given, covAvail)
%
%   o         parsed options with fields models, policyModels, policyLabels, regModels, staticModels,
%             covariates, policyCovariates
%   given     names of the options set by the caller
%   covAvail  covariate columns available in the data (wrapCovAvail)
%   Presets of 'models' (several presets give the union):
%     "all"         policy: static, policyGradient, threshold, thresholdPreCue. Static regressions:
%                   t, mix, t_cov, mix_cov. Dynamic regressions: TR2_mix, TR2_mix_cov, TR2_log_t.
%     "quick"       policy: static. Static regression: mix. Dynamic regression: TR2_mix.
%     "rl"          the policy models of "all"
%     "regression"  the static and dynamic regressions of "all"
%     "dist"        the lick-time distribution alone
%   A non-empty explicit list ('policyModels', 'regModels', 'staticModels') replaces the list of its
%   branch. A model with covariates keeps the covariate columns that are available. It is left out
%   when none is available.
%   M.V, M.labels   policy models (ttModel argument lists) and their labels
%   M.regs          ttRegModel specifications of the dynamic regressions
%   M.sregs         static regressions: label, name, model ("t" or "mix"), cov (column names)
%   M.skipped       names of the models left out for lack of covariates
%   M.notes         messages about models left out or covariate columns dropped
pre = lower(string(o.models)); pre = pre(:)'; known = ["all", "quick", "rl", "regression", "dist"];
if ~all(ismember(pre, known)), error('wrapDefaults:models', 'models preset %s not recognised (all, quick, rl, regression, dist)', pre(find(~ismember(pre, known), 1))); end
has = @(s) any(ismember(pre, s)); V = {}; labels = strings(1, 0); regNames = strings(1, 0); st = strings(1, 0);
thr = {'family', 'lnexp', 'timed', 'historyLearn', 'early', 'historyLearn', 'rule', 'threshold'}; sta = {'family', 'lnexp', 'timed', 'fixed', 'early', 'fixed'};
if has(["all", "rl"])
    V = {sta, {'family', 'lnexp', 'timed', 'historyLearn', 'early', 'fixed', 'signal', 'rate', 'rule', 'pg'}, thr, [thr, {'covariates', o.policyCovariates}]};
    labels = ["static", "policyGradient", "threshold", "thresholdPreCue"];
elseif has("quick")
    V = {sta}; labels = "static";
end
if has(["all", "regression"]), regNames = ["TR2_mix", "TR2_mix_cov", "TR2_log_t"]; st = ["t", "mix", "t_cov", "mix_cov"]; elseif has("quick"), regNames = "TR2_mix"; st = "mix"; end
if ismember('policyModels', given) && ~isempty(o.policyModels), V = o.policyModels(:)'; labels = string(o.policyLabels(:))'; end
if isempty(labels) && ~isempty(V), labels = string(cellfun(@shortName, V, 'UniformOutput', false)); end
if numel(labels) ~= numel(V), error('wrapDefaults:labels', '%d policy models and %d labels', numel(V), numel(labels)); end
if ismember('staticModels', given), st = string(o.staticModels); st = st(:)'; end
regs = {};
if ismember('regModels', given) && ~isempty(o.regModels)
    if isstruct(o.regModels), regs = num2cell(o.regModels(:)'); else, regs = arrayfun(@(m) ttRegModel(m), string(o.regModels(:))', 'UniformOutput', false); end
else
    for nm = regNames
        if endsWith(nm, "_cov"), regs{end+1} = ttRegModel(extractBefore(nm, strlength(nm) - 3), 'covariates', o.covariates); else, regs{end+1} = ttRegModel(nm); end %#ok<AGROW>
    end
end
skipped = strings(1, 0); notes = strings(1, 0); keep = true(1, numel(V));
for k = 1:numel(V)
    m = ttModel(V{k}{:}); if m.nCov == 0, continue; end
    [use, note] = available(m.cov, covAvail, "policy model " + labels(k)); notes = [notes, note]; %#ok<AGROW>
    if isempty(use), keep(k) = false; skipped(end+1) = "rl " + labels(k); elseif numel(use) < m.nCov, V{k} = [V{k}, {'covariates', use}]; end %#ok<AGROW>
end
V = V(keep); labels = string(matlab.lang.makeValidName(labels(keep))); keep = true(1, numel(regs));
for k = 1:numel(regs)
    if ~isfield(regs{k}, 'cov'), regs{k}.cov = strings(1, 0); regs{k}.scaling = "pooled"; end
    regs{k}.name = string(matlab.lang.makeValidName(regs{k}.name)); if isempty(regs{k}.cov), continue; end
    [use, note] = available(regs{k}.cov, covAvail, "regression " + regs{k}.name); notes = [notes, note]; %#ok<AGROW>
    if isempty(use), keep(k) = false; skipped(end+1) = "reg " + regs{k}.name; else, regs{k}.cov = use; end %#ok<AGROW>
end
regs = regs(keep); if isempty(regs), regs = struct('name', {}); else, regs = [regs{:}]; end
sregs = struct('label', {}, 'name', {}, 'model', {}, 'cov', {});
for s = st
    tok = regexp(char(s), '^(static_)?(t|mix)(_cov)?$', 'tokens', 'once'); if isempty(tok), error('wrapDefaults:static', 'static regression %s not recognised (t, mix, t_cov, mix_cov)', s); end
    lab = string([tok{2}, tok{3}]); use = strings(1, 0);
    if ~isempty(tok{3})
        [use, note] = available(ttCovariateNames(o.covariates), covAvail, "static regression " + lab); notes = [notes, note]; %#ok<AGROW>
        if isempty(use), skipped(end+1) = "sreg " + lab; continue; end %#ok<AGROW>
    end
    sregs(end+1) = struct('label', lab, 'name', "static_" + lab, 'model', string(tok{2}), 'cov', use); %#ok<AGROW>
end
M = struct('V', {V}, 'labels', labels, 'regs', regs, 'sregs', sregs, 'skipped', skipped, 'notes', notes);
end

function [use, note] = available(want, covAvail, what)
use = want(ismember(want, covAvail)); note = strings(1, 0);
if isempty(use), note = what + " left out: no covariates in the data";
elseif numel(use) < numel(want), note = what + ": covariates absent from the data and left out: " + strjoin(erase(want(~ismember(want, covAvail)), "preCue_"), ", "); end
end

function s = shortName(v)
m = ttModel(v{:}); s = m.shortName;
end
