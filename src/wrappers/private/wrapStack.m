function T = wrapStack(C)
%WRAPSTACK  Tables stacked by rows over the union of their columns.
%
%   T = wrapStack(C)
%
%   C is a cell array of tables. A column absent from a table is filled with NaN (numeric and
%   logical columns), "" (string columns) or NaT. Column order: first appearance.
C = C(~cellfun(@isempty, C)); if isempty(C), T = table(); return; end
names = {}; for i = 1:numel(C), v = C{i}.Properties.VariableNames; names = [names, v(~ismember(v, names))]; end %#ok<AGROW>
for i = 1:numel(C)
    miss = names(~ismember(names, C{i}.Properties.VariableNames)); h = height(C{i});
    for j = 1:numel(miss)
        src = []; for k = 1:numel(C), if ismember(miss{j}, C{k}.Properties.VariableNames), src = C{k}.(miss{j}); break; end, end
        w = size(src, 2);
        if isstring(src), C{i}.(miss{j}) = repmat("", h, w); elseif isdatetime(src), C{i}.(miss{j}) = NaT(h, w); else, C{i}.(miss{j}) = nan(h, w); end
    end
    C{i} = C{i}(:, names);
end
T = vertcat(C{:});
end
