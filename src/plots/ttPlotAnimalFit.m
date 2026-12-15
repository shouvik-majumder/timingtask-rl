function files = ttPlotAnimalFit(R, varargin)
%TTPLOTANIMALFIT  Figures of one animal fitted by ttFitAnimalAll: fitted quantities by session with the phases marked.
%
%   files = ttPlotAnimalFit(R)
%   files = ttPlotAnimalFit(R, 'outDir', d, 'figures', ["policy", "regression", "covariates", "scores"], 'policy', "threshold", 'static', "mix", 'resolution', 140)
%
%   R is the output of ttFitAnimalAll. Sessions are placed by sessionIndex. Runs of sessions of one
%   phase alternate between a white and a grey background, with the phase name at the top. Points
%   are the session estimates and bars +-1.96 SD (no bar where the SD is undefined).
%     policy      one panel per parameter of one policy model ('policy': label, default "threshold"
%                 when fitted, else the first model)
%     regression  one panel per coefficient of one static regression ('static': label, default
%                 "mix" when fitted, else the first), its scale and the weight of the exponential
%                 component, and the session mean of the smoothed bias term of every dynamic
%                 regression (log s)
%     covariates  one panel per covariate: its coefficient in every model with covariates (log s
%                 per log unit)
%     scores      mean log density of the lick time (log 1/s) and r of log predicted median with log
%                 lick time, per model (solid: distribution and policy models, dashed: dynamic
%                 regressions, dotted: static regressions). The scored trials follow the scoring
%                 mode of the fit (R.settings.scoring, ttFitSessionAll 'scoring'), which the title
%                 states: the last 30 % of the fitted trials from fits on the first 70 % ("split",
%                 "both"), the last 30 % from the whole-session fits ("none"), or all fitted trials
%                 from the whole-session fits ("shuffle"). Open markers without a line: mean over
%                 the shuffled copies, when the fit has them.
%   A figure without content for the fitted models is left out. With 'outDir' the figures are
%   printed to <outDir>/<animal>_<figure>.png and closed, and files lists the PNG paths. Without it
%   the figures stay open and files is empty.
p = inputParser; p.addParameter('outDir', '', @(x) ischar(x) || isstring(x)); p.addParameter('figures', ["policy", "regression", "covariates", "scores"], @(x) isstring(x) || iscellstr(x));
p.addParameter('policy', "", @(x) ischar(x) || isstring(x)); p.addParameter('static', "", @(x) ischar(x) || isstring(x)); p.addParameter('resolution', 140, @isnumeric); p.parse(varargin{:}); o = p.Results;
vis = 'on'; if string(o.outDir) ~= "", vis = 'off'; if ~exist(o.outDir, 'dir'), mkdir(o.outDir); end, end
S = sortrows(R.summary(:, {'session', 'sessionIndex', 'phase'}), 'sessionIndex'); P = R.params(R.params.unit == "session", :); [~, loc] = ismember(P.session, S.session); P.x = S.sessionIndex(loc);
F = R.fits(R.fits.unit == "session", :); [~, loc] = ismember(F.session, S.session); F.x = S.sessionIndex(loc); files = strings(0, 1); cvn = erase(ttCovariateNames("all"), "preCue_");
for fg = string(o.figures)
    f = [];
    switch fg
        case "policy"
            lb = unique(P.label(P.branch == "rl"), 'stable'); if isempty(lb), continue; end
            pick = string(o.policy); if pick == "", pick = lb(1); if ismember("threshold", lb), pick = "threshold"; end, end
            q = P(P.branch == "rl" & P.label == pick & P.param ~= "exitflag", :); pn = unique(q.param, 'stable'); if isempty(pn), continue; end
            f = grid(vis, numel(pn));
            for i = 1:numel(pn), ax = nexttile; r = q(q.param == pn(i), :); series(ax, S, r.x, r.value, r.sd, [0 0 0]); title(ax, pn(i), 'FontWeight', 'normal', 'Interpreter', 'none'); end
            finish(f, sprintf('%s, policy model %s: parameters by session', R.animal, pick));
        case "regression"
            lb = unique(P.label(P.branch == "sreg"), 'stable'); q = P([], :); pick = "";
            if ~isempty(lb), pick = string(o.static); if pick == "", pick = lb(1); if ismember("mix", lb), pick = "mix"; end, end, q = P(P.branch == "sreg" & P.label == pick, :); end
            pn = unique(q.param(startsWith(q.param, "coef_") | ismember(q.param, ["scale", "wExp"])), 'stable'); g = P(P.branch == "reg" & P.param == "biasSmoothMean", :); gl = unique(g.label, 'stable');
            if isempty(pn) && isempty(gl), continue; end
            f = grid(vis, numel(pn) + ~isempty(gl));
            for i = 1:numel(pn), ax = nexttile; r = q(q.param == pn(i), :); series(ax, S, r.x, r.value, r.sd, [0 0 0]); title(ax, "static " + pick + ": " + erase(pn(i), "coef_"), 'FontWeight', 'normal', 'Interpreter', 'none'); end
            if ~isempty(gl)
                ax = nexttile; c = palette(numel(gl)); h = gobjects(numel(gl), 1);
                for k = 1:numel(gl), r = g(g.label == gl(k), :); h(k) = series(ax, S, r.x, r.value, nan(height(r), 1), c(k, :)); end
                title(ax, 'dynamic: mean smoothed bias (log s)', 'FontWeight', 'normal'); legend(ax, h, gl, 'Box', 'off', 'Interpreter', 'none', 'FontSize', 8, 'Location', 'southoutside');
            end
            finish(f, sprintf('%s: regression coefficients by session', R.animal));
        case "covariates"
            isc = (P.branch == "rl" & startsWith(P.param, "b_") & ismember(erase(P.param, "b_"), cvn)) | (ismember(P.branch, ["sreg", "reg"]) & ismember(erase(P.param, "coef_"), cvn));
            q = P(isc, :); if isempty(q), continue; end
            q.cov = erase(erase(q.param, "coef_"), "b_"); q.model = q.branch + " " + q.label; cn = unique(q.cov, 'stable'); md = unique(q.model, 'stable'); c = palette(numel(md));
            f = grid(vis, numel(cn));
            for i = 1:numel(cn)
                ax = nexttile; h = gobjects(numel(md), 1);
                for k = 1:numel(md), r = q(q.cov == cn(i) & q.model == md(k), :); h(k) = series(ax, S, r.x + (k - (numel(md) + 1) / 2) * 0.15, r.value, r.sd, c(k, :)); end
                title(ax, cn(i), 'FontWeight', 'normal', 'Interpreter', 'none'); if i == numel(cn), lg = legend(ax, h, md, 'Box', 'off', 'Interpreter', 'none', 'FontSize', 9); lg.Layout.Tile = 'east'; end
            end
            finish(f, sprintf('%s: covariate coefficients by session (log s per log unit)', R.animal));
        case "scores"
            F.model = F.branch + " " + F.label; mo = unique(F.model, 'stable'); br = extractBefore(mo, " "); c = zeros(numel(mo), 3); ls = repmat("-", numel(mo), 1);
            for b = unique(br, 'stable')', i = find(br == b); c(i, :) = palette(numel(i)); if b == "reg", ls(i) = "--"; elseif b == "sreg", ls(i) = ":"; end, end
            f = figure('Visible', vis, 'Color', 'w', 'Position', [50 50 1250 430]); style(f);
            md = "none"; if ismember('scoring', F.Properties.VariableNames), md = F.scoring(1); end, sh = ismember(md, ["shuffle", "both"]) && any(F.nShuffle > 0);
            tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact'); q = ["lpd30", "rLog30"]; if md == "shuffle", q = ["lpdAll", "rLogAll"]; end, yl = {'log density of the lick time (log 1/s)', 'r of log predicted median with log lick time'};
            for j = 1:2
                ax = nexttile; h = gobjects(numel(mo), 1);
                for k = 1:numel(mo)
                    r = F(F.model == mo(k), :); h(k) = series(ax, S, r.x, r.(q(j)), nan(height(r), 1), c(k, :)); set(h(k), 'LineStyle', ls(k), 'LineWidth', 1.2);
                    if sh, hh = series(ax, S, r.x, r.(q(j) + "_sh"), nan(height(r), 1), c(k, :)); set(hh, 'MarkerFaceColor', 'w', 'HandleVisibility', 'off'); end
                end
                ylabel(ax, yl{j}); xlabel(ax, 'session'); if j == 2, lg = legend(ax, h, mo, 'Box', 'off', 'Interpreter', 'none', 'FontSize', 9); lg.Layout.Tile = 'east'; end
            end
            switch md
                case {"split", "both"}, w = 'scored trials of the last 30 % of the fitted trials, models fitted on the first 70 %';
                case "shuffle", w = 'all fitted trials, models fitted on all fitted trials';
                otherwise, w = 'last 30 % of the fitted trials, models fitted on all fitted trials';
            end
            if sh, w = sprintf('%s. Open markers: shuffled copies (%s, mean of %d)', w, R.settings.shuffle, max(F.nShuffle)); end
            finish(f, {sprintf('%s: scores by session', R.animal), w});
        otherwise
            error('ttPlotAnimalFit:figure', 'unknown figure %s', fg);
    end
    if string(o.outDir) ~= "" && ~isempty(f)
        fn = fullfile(o.outDir, R.animal + "_" + fg + ".png"); print(f, '-dpng', sprintf('-r%d', o.resolution), fn); close(f); files(end+1, 1) = fn; %#ok<AGROW>
    end
end
end

function f = grid(vis, n)
nc = min(n, 4); nr = ceil(n / nc); f = figure('Visible', vis, 'Color', 'w', 'Position', [50 50 320 * nc + 60, 230 * nr + 90]); style(f);
tiledlayout(f, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function style(f)
set(f, 'DefaultAxesFontName', 'Arial', 'DefaultAxesFontSize', 10, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off', 'DefaultAxesLineWidth', 1, ...
    'DefaultAxesXColor', 'k', 'DefaultAxesYColor', 'k', 'DefaultAxesXGrid', 'off', 'DefaultAxesYGrid', 'off', 'DefaultAxesColor', 'w');
end

function finish(f, ttl)
ax = findobj(f, 'Type', 'axes'); for i = 1:numel(ax), if isempty(ax(i).XLabel.String), xlabel(ax(i), 'session'); end, end
sgtitle(f, ttl, 'FontSize', 12, 'Interpreter', 'none');
end

function h = series(ax, S, x, y, sd, col)
% session estimates with 1.96 SD bars over the phase bands
hold(ax, 'on'); e = 1.96 * sd; e(~isfinite(e)) = 0; [x, k] = sort(x); y = y(k); e = e(k);
h = errorbar(ax, x, y, e, 'o', 'Color', col, 'MarkerFaceColor', col, 'CapSize', 0, 'LineWidth', 1, 'MarkerSize', 4);
if isempty(findobj(ax, 'Tag', 'phaseBand')) && ~isempty(S)
    xs = S.sessionIndex; ph = string(S.phase); st = [1; find(ph(2:end) ~= ph(1:end-1)) + 1]; en = [st(2:end) - 1; numel(xs)]; xlim(ax, [min(xs) - 0.6, max(xs) + 0.6]); if numel(xs) <= 20, set(ax, 'XTick', unique(xs)); end
    for j = 1:numel(st)
        if mod(j, 2) == 0, pb = patch(ax, [xs(st(j)) - 0.5, xs(en(j)) + 0.5, xs(en(j)) + 0.5, xs(st(j)) - 0.5], [-1 -1 1 1] * 1e6, [0.92 0.92 0.92], 'EdgeColor', 'none', 'Tag', 'phaseBand', 'HandleVisibility', 'off'); uistack(pb, 'bottom'); end
        text(ax, xs(st(j)) - 0.35, 1, ph(st(j)), 'Units', 'data', 'Rotation', 90, 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', 'FontSize', 7, 'Interpreter', 'none', 'Tag', 'phaseLabel', 'Color', [0.35 0.35 0.35]);
    end
    if isempty(findobj(ax, 'Tag', 'phaseBand')), patch(ax, [0 0 0 0], [0 0 0 0], 'w', 'EdgeColor', 'none', 'Tag', 'phaseBand', 'HandleVisibility', 'off'); end
    set(ax, 'Layer', 'top');
end
% y limits from the data of the axes, phase labels at the top edge
d = findobj(ax, 'Type', 'errorbar'); lo = inf; hi = -inf;
for i = 1:numel(d), yy = d(i).YData; ee = d(i).YPositiveDelta; if isempty(ee), ee = zeros(size(yy)); end, lo = min([lo, yy - ee]); hi = max([hi, yy + ee]); end
if ~isfinite(lo) || ~isfinite(hi), lo = 0; hi = 1; end, if hi - lo < 1e-9, lo = lo - 0.5; hi = hi + 0.5; end
pad = 0.12 * (hi - lo); ylim(ax, [lo - pad, hi + 5 * pad]); tx = findobj(ax, 'Tag', 'phaseLabel'); for i = 1:numel(tx), tx(i).Position(2) = hi + 4.8 * pad; end
end

function c = palette(n)
c = [0 0.45 0.70; 0.84 0.37 0; 0 0.62 0.45; 0.80 0.47 0.65; 0.90 0.62 0; 0.34 0.71 0.91; 0.45 0.45 0.45; 0 0 0];
c = c(mod((1:max(n, 1)) - 1, size(c, 1)) + 1, :);
end
