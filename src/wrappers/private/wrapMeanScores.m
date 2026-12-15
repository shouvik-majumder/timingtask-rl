function S = wrapMeanScores(C)
%WRAPMEANSCORES  Mean over copies of the score tables of wrapScores.
%
%   S = wrapMeanScores(C)
%
%   C is a cell array of wrapScores tables with the same models. Every score column is averaged
%   over the copies in which it is defined.
S = C{1}; v = string(S.Properties.VariableNames); v = v(~ismember(v, ["branch", "label"]));
for c = v, A = cellfun(@(t) t.(c), C(:)', 'UniformOutput', false); S.(c) = mean([A{:}], 2, 'omitnan'); end
end
