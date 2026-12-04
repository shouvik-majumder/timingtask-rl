function [V, labels, regs] = wrapDefaults(V, labels, regModels)
%WRAPDEFAULTS  Policy model specifications, their labels and the regression specifications of the session wrappers.
%
%   [V, labels, regs] = wrapDefaults(V, labels, regModels)
%
%   Empty V gives the static policy, the policy-gradient actor with history and the threshold-tracking
%   actor with history and a learning early component, labelled static, policyGradient, threshold.
%   Empty labels give model.shortName. regs is a struct array of ttRegModel specifications.
if isempty(V)
    V = {{'family', 'lnexp', 'timed', 'fixed', 'early', 'fixed'}, ...
         {'family', 'lnexp', 'timed', 'historyLearn', 'early', 'fixed', 'signal', 'rate', 'rule', 'pg'}, ...
         {'family', 'lnexp', 'timed', 'historyLearn', 'early', 'historyLearn', 'rule', 'threshold'}};
    if isempty(labels), labels = ["static", "policyGradient", "threshold"]; end
end
if isempty(labels), labels = string(cellfun(@shortName, V, 'UniformOutput', false)); end
labels = string(labels(:))'; if numel(labels) ~= numel(V), error('wrapDefaults:labels', '%d policy models and %d labels', numel(V), numel(labels)); end
labels = string(matlab.lang.makeValidName(labels));
if isstruct(regModels), regs = regModels(:)'; else, regs = arrayfun(@(m) ttRegModel(m), string(regModels(:))'); end
for k = 1:numel(regs), regs(k).name = string(matlab.lang.makeValidName(regs(k).name)); end
end

function s = shortName(v)
m = ttModel(v{:}); s = m.shortName;
end
