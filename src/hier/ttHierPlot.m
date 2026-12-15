function fig = ttHierPlot(in, varargin)
%TTHIERPLOT  Fixed effects of a hierarchical fit, or group effects of ttHierGroupTest, with 95 % intervals.
%
%   fig = ttHierPlot(fit)
%   fig = ttHierPlot(G)
%   fig = ttHierPlot(in, 'coefficients', ["intercept", "logLick1"], 'terms', [...], 'alpha', 0.05)
%
%   fit (ttHierFit, ttHierDyn): one panel per coefficient, the estimate of every session-level
%   fixed effect (columns of f_s on the horizontal axis) with estimate -+ 1.96 SE (static fits).
%   G (ttHierGroupTest): one panel per coefficient, the group effect (first minus second group)
%   per phase and pair with the Wald interval estimate -+ 1.96 SE. Filled markers: permutation
%   p < alpha. Open markers otherwise. The legend of the pairs lies above the panels, outside the axes.
%   Vertical axis: log s (intercept) or log s per SD of the regressor (slopes).
%   'coefficients' and 'terms' select panels and fixed-effect columns. Defaults: all.
p = inputParser; p.addParameter('coefficients', strings(1, 0), @(x) ischar(x) || isstring(x) || iscellstr(x)); p.addParameter('terms', strings(1, 0), @(x) ischar(x) || isstring(x) || iscellstr(x));
p.addParameter('alpha', 0.05, @isnumeric); p.parse(varargin{:}); o = p.Results; isG = isfield(in, 'effects'); cols = [0.2 0.2 0.2; 0.85 0.2 0.1; 0.1 0.4 0.8; 0.2 0.6 0.2; 0.6 0.3 0.7; 0.9 0.6 0.1];
if isG, T = in.effects; names = unique(T.coef, 'stable')'; else, T = in.fixed; names = in.names; end
if ~isempty(o.coefficients), names = names(ismember(names, string(o.coefficients))); end
n = numel(names); nc = ceil(sqrt(n)); nr = ceil(n / nc); fig = figure('Color', 'w', 'Position', [60 60 max(420, 300 * nc) max(300, 230 * nr)]);
tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:n
    ax = nexttile(tl); hold(ax, 'on'); q = T(T.coef == names(i), :); hh = gobjects(0); lab = strings(1, 0);
    if isG
        lev = unique(q.phase, 'stable')'; pr = unique(q.groupA + " - " + q.groupB, 'stable')'; nS = numel(pr);
        for k = 1:nS
            r = q(q.groupA + " - " + q.groupB == pr(k), :); [~, x] = ismember(r.phase, lev); xo = x + (k - (nS + 1) / 2) * 0.22; c = cols(1 + mod(k - 1, size(cols, 1)), :);
            errorbar(xo, r.estimate, 1.96 * r.se, 'LineStyle', 'none', 'Color', c, 'LineWidth', 1.1, 'CapSize', 0);
            sg = r.pPerm < o.alpha; hh(end + 1) = plot(xo(~sg), r.estimate(~sg), 'o', 'Color', c, 'MarkerFaceColor', 'w', 'MarkerSize', 5); plot(xo(sg), r.estimate(sg), 'o', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 5); lab(end + 1) = pr(k); %#ok<AGROW>
            if isempty(xo(~sg)), hh(end) = plot(nan, nan, 'o', 'Color', c, 'MarkerFaceColor', 'w', 'MarkerSize', 5); end
        end
        if i == 1 && nS > 0, lg = legend(ax, hh, cellstr(lab), 'Box', 'off', 'FontSize', 8, 'Orientation', 'horizontal', 'Interpreter', 'none'); lg.Layout.Tile = 'north'; end
    else
        lev = unique(q.term, 'stable')'; if ~isempty(o.terms), lev = lev(ismember(lev, string(o.terms))); q = q(ismember(q.term, lev), :); end
        [~, x] = ismember(q.term, lev);
        if ismember('se', q.Properties.VariableNames), errorbar(x, q.estimate, 1.96 * q.se, 'LineStyle', 'none', 'Color', cols(1, :), 'LineWidth', 1.1, 'CapSize', 0); end
        plot(x, q.estimate, 'o', 'Color', cols(1, :), 'MarkerFaceColor', cols(1, :), 'MarkerSize', 5);
    end
    h0 = yline(ax, 0, 'k:'); h0.Annotation.LegendInformation.IconDisplayStyle = 'off';
    set(ax, 'XTick', 1:numel(lev), 'XTickLabel', cellstr(lev), 'TickLabelInterpreter', 'none', 'Box', 'off', 'XGrid', 'off', 'YGrid', 'off', 'TickDir', 'out', 'FontSize', 8, 'Color', 'w'); xtickangle(ax, 40); xlim(ax, [0.4, numel(lev) + 0.6]);
    un = 'log s per SD'; if names(i) == "intercept", un = 'log s'; end
    if isG, ylabel(ax, sprintf('group effect (%s)', un)); else, ylabel(ax, sprintf('fixed effect (%s)', un)); end
    title(ax, names(i), 'Interpreter', 'none', 'FontWeight', 'normal', 'FontSize', 9);
end
end
