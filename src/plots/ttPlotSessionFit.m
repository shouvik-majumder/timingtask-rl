function files = ttPlotSessionFit(R, varargin)
%TTPLOTSESSIONFIT  Figures of one session fitted by ttFitSessionAll or ttFitAnimalAll: distribution, policy models, regressions, summary.
%
%   files = ttPlotSessionFit(R)
%   files = ttPlotSessionFit(R, 'outDir', d, 'branches', ["dist", "rl", "reg", "summary"], 'resolution', 140)
%
%   R is the output of ttFitSessionAll (or one element of ttFitAnimalAll's R.sessions, or the R
%   variable of a saved <session>_fits.mat). Trials are placed by trialNum. Lick-time panels show
%   the lick times of the fitted trials (dots), the trials removed by 'dropFirst' (open circles on
%   a grey band), the required delay (black steps) and the start of the last 30 % of the fitted
%   trials (dotted line). Model quantities are drawn through the fitted trials. Scatter panels show
%   predicted against observed lick time on the last 30 % of the fitted trials, with the
%   correlation r and the median absolute error.
%     dist     per fit (session, then each delay block): histogram of lick times (density, 1/s) with
%              the fitted density and its timed and early components
%     rl       lick times with the timed median of each policy model, P(early component) (dots:
%              posterior probability given the lick, lines: the model's weight of the early
%              component), the step of the timed intercept after each trial (log s), and per model
%              the predicted median against the observed lick time
%     reg      per regression: lick times with the prediction from earlier trials and the bias term
%              as a lick time (s), and predicted against observed lick time
%     summary  lick times with the timed medians and the regression bias terms, the session's
%              lick-time distribution, P(early component) from each branch, and the median absolute
%              error of every model on the last 30 % of the fitted trials
%   With 'outDir' the figures are printed to <outDir>/<session>_<branch>.png and closed, and files
%   lists the PNG paths. Without it the figures stay open and files is empty.
p = inputParser; p.addParameter('outDir', '', @(x) ischar(x) || isstring(x)); p.addParameter('branches', ["dist", "rl", "reg", "summary"], @(x) isstring(x) || iscellstr(x));
p.addParameter('resolution', 140, @isnumeric); p.parse(varargin{:}); o = p.Results;
vis = 'on'; if string(o.outDir) ~= "", vis = 'off'; if ~exist(o.outDir, 'dir'), mkdir(o.outDir); end, end
t = R.trials; files = strings(0, 1); nR = numel(R.rl); nG = numel(R.reg);
cR = [0.35 0.35 0.35; 0.2 0.45 0.8; 0.85 0.2 0.1]; if nR > 3, cR = lines(nR); end
cG = [0.95 0.6 0.1; 0.55 0.25 0.7; 0.2 0.6 0.3]; if nG > 3, cG = lines(nG); end
lm = prctile(t.lickTime(t.cued), 98) * 1.15; ymax = max(lm, min(max(t.delay(t.cued)) * 1.1, 2 * lm)); ttl = sprintf('%s, %d trials, %d fitted', R.session, height(t), sum(t.fitted));
if R.settings.dropFirst > 0, ttl = sprintf('%s, first %d trials removed', ttl, R.settings.dropFirst); end
for br = string(o.branches)
    switch br
        case "dist"
            U = R.dist.units; nu = height(U); nc = min(nu, 3); nr = ceil(nu / nc);
            f = newFig(vis, [50 50 480 * nc + 80, 400 * nr + 60]);
            for u = 1:nu
                ax = subplot(nr, nc, u); m = t.fitted; if u > 1, m = m & abs(t.dist_blockDelay - U.delayLevel(u)) < 1e-9; end
                h = density(ax, t.lickTime(m), R.dist.curves{u}); sm = jsondecode(U.summary(u)); s2 = '';
                if isfield(sm, 'weight_exp'), s2 = sprintf(', early weight %.2f', sm.weight_exp); end
                title(ax, {char(U.unit(u)), sprintf('n = %d, median %.2f s%s', U.nTrials(u), U.predMedian(u), s2)}, 'FontWeight', 'normal');
                if u == 1, legend(ax, h, {'fitted density', 'timed component', 'early component'}, 'Box', 'off', 'Location', 'northeast', 'FontSize', 9); end
            end
            sgtitle(f, sprintf('%s: %s', ttl, R.dist.family), 'FontSize', 12, 'Interpreter', 'none');
        case "rl"
            if nR == 0, continue; end
            f = newFig(vis, [50 50 1500 1000]);
            ax = axes(f, 'Position', [0.06 0.56 0.6 0.32]); [hh, lb] = licks(ax, t, ymax);
            for k = 1:nR, hh(end+1) = curve(ax, t, t.("rl_" + R.rl(k).label + "_timedMedian"), '-', 'Color', cR(k, :), 'LineWidth', 1.6); lb{end+1} = ['timed median, ', char(R.rl(k).label)]; end %#ok<AGROW>
            legend(ax, hh, lb, 'Location', 'northoutside', 'NumColumns', 3, 'Box', 'off', 'FontSize', 10, 'AutoUpdate', 'off'); ylabel(ax, 'lick time (s)'); ax.XTickLabel = [];
            title(ax, ttl, 'FontWeight', 'normal', 'Interpreter', 'none', 'Units', 'normalized', 'Position', [0.5 1.25]);
            ax2 = axes(f, 'Position', [0.06 0.31 0.6 0.19]); hold(ax2, 'on');
            for k = 1:nR
                L = "rl_" + R.rl(k).label + "_"; scatter(ax2, t.trialNum, t.(L + "resp"), 6, cR(k, :), 'filled', 'MarkerFaceAlpha', 0.35);
                curve(ax2, t, t.(L + "piEarly"), '-', 'Color', cR(k, :), 'LineWidth', 1.2);
            end
            ylim(ax2, [0 1]); xlim(ax2, xlim(ax)); ylabel(ax2, {'P(early component)', 'dots: given the lick, lines: weight'}); ax2.XTickLabel = [];
            ax3 = axes(f, 'Position', [0.06 0.07 0.6 0.19]); hold(ax3, 'on'); moved = false;
            for k = 1:nR, s = t.("rl_" + R.rl(k).label + "_step"); if any(s ~= 0 & isfinite(s)), curve(ax3, t, s, '-', 'Color', cR(k, :), 'LineWidth', 0.9); moved = true; end, end
            if ~moved, text(ax3, 0.5, 0.75, 'no model moves its timed intercept in this session (fitted learning rates 0)', 'Units', 'normalized', 'HorizontalAlignment', 'center', 'FontSize', 10, 'Color', [0.3 0.3 0.3]); end
            yline(ax3, 0, 'k:'); xlim(ax3, xlim(ax)); ylabel(ax3, {'step of the timed', 'intercept (log s)'}); xlabel(ax3, 'trial');
            sc = scatterColumn(f, nR);
            for k = 1:nR, scatterPanel(sc(k), t, t.("rl_" + R.rl(k).label + "_predMedian"), char(R.rl(k).label), cR(k, :), k == nR); end
        case "reg"
            if nG == 0, continue; end
            f = newFig(vis, [50 50 1500 360 * nG + 90]); hRow = 0.84 / nG;
            for k = 1:nG
                y0 = 0.07 + (nG - k) * hRow; L = "reg_" + R.reg(k).label + "_";
                ax = axes(f, 'Position', [0.06 y0 0.6 hRow * 0.7]); [hh, lb] = licks(ax, t, ymax);
                hh(end+1) = curve(ax, t, t.(L + "pred"), '-', 'Color', [0.2 0.45 0.8], 'LineWidth', 0.8); %#ok<AGROW>
                hh(end+1) = curve(ax, t, t.(L + "bias"), '-', 'Color', [0.8 0.1 0.1], 'LineWidth', 2.2); %#ok<AGROW>
                legend(ax, hh, [lb, {'prediction from earlier trials', 'bias (median of timed licks at average history)'}], 'Location', 'northoutside', 'NumColumns', 3, 'Box', 'off', 'FontSize', 10, 'AutoUpdate', 'off');
                ylabel(ax, 'lick time (s)'); if k == nG, xlabel(ax, 'trial'); end
                text(ax, 0.995, 0.97, char(R.reg(k).label), 'Units', 'normalized', 'Interpreter', 'none', 'FontSize', 11, 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
                as = axes(f, 'Position', [0.74 y0 0.2 hRow * 0.7]); scatterPanel(as, t, t.(L + "pred"), char(R.reg(k).label), [0.3 0.3 0.3], true);
            end
            sgtitle(f, ttl, 'FontSize', 12, 'Interpreter', 'none');
        case "summary"
            f = newFig(vis, [50 50 1600 920]);
            ax = axes(f, 'Position', [0.05 0.55 0.62 0.3]); [hh, lb] = licks(ax, t, ymax);
            for k = 1:nR, hh(end+1) = curve(ax, t, t.("rl_" + R.rl(k).label + "_timedMedian"), '-', 'Color', cR(k, :), 'LineWidth', 1.4); lb{end+1} = ['policy timed median, ', char(R.rl(k).label)]; end %#ok<AGROW>
            for k = 1:nG, hh(end+1) = curve(ax, t, t.("reg_" + R.reg(k).label + "_bias"), '--', 'Color', cG(k, :), 'LineWidth', 1.6); lb{end+1} = ['regression bias, ', char(R.reg(k).label)]; end %#ok<AGROW>
            legend(ax, hh, lb, 'Location', 'northoutside', 'NumColumns', 3, 'Box', 'off', 'FontSize', 9.5, 'AutoUpdate', 'off', 'Interpreter', 'none'); ylabel(ax, 'lick time (s)'); ax.XTickLabel = [];
            title(ax, ttl, 'FontWeight', 'normal', 'Interpreter', 'none', 'Units', 'normalized', 'Position', [0.5 1.32]);
            ax2 = axes(f, 'Position', [0.05 0.08 0.62 0.36]); hold(ax2, 'on'); hh = scatter(ax2, t.trialNum, t.dist_pEarly, 7, [0.5 0.5 0.5], 'filled', 'MarkerFaceAlpha', 0.5); lb = {['distribution fit (', char(R.dist.family), '), given the lick']};
            for k = 1:nR, hh(end+1) = curve(ax2, t, t.("rl_" + R.rl(k).label + "_piEarly"), '-', 'Color', cR(k, :), 'LineWidth', 1.2); lb{end+1} = ['policy weight, ', char(R.rl(k).label)]; end %#ok<AGROW>
            for k = 1:nG, w = t.("reg_" + R.reg(k).label + "_w"); if any(w > 0), hh(end+1) = curve(ax2, t, w, '--', 'Color', cG(k, :), 'LineWidth', 1.4); lb{end+1} = ['regression weight, ', char(R.reg(k).label)]; end, end %#ok<AGROW>
            ylim(ax2, [0 1]); xlim(ax2, xlim(ax)); xlabel(ax2, 'trial'); ylabel(ax2, 'P(early component)');
            legend(ax2, hh, lb, 'Location', 'northoutside', 'NumColumns', 3, 'Box', 'off', 'FontSize', 9.5, 'Interpreter', 'none');
            ax3 = axes(f, 'Position', [0.74 0.58 0.23 0.3]); h = density(ax3, t.lickTime(t.fitted), R.dist.curves{1});
            title(ax3, 'session lick-time distribution', 'FontWeight', 'normal'); legend(ax3, h, {'fitted density', 'timed', 'early'}, 'Box', 'off', 'FontSize', 9);
            F = R.fits(R.fits.unit == "session" & isfinite(R.fits.mae30), :); nf = height(F);
            ax4 = axes(f, 'Position', [0.84 0.08 0.13 0.38]); hold(ax4, 'on');
            barh(ax4, 1:nf, F.mae30, 0.6, 'FaceColor', [0.6 0.6 0.6], 'EdgeColor', 'none'); set(ax4, 'YDir', 'reverse', 'YTick', 1:nf, 'YTickLabel', F.branch + " " + F.label, 'TickLabelInterpreter', 'none');
            for i = 1:nf, if isfinite(F.r30(i)), text(ax4, F.mae30(i), i, sprintf(' r %.2f', F.r30(i)), 'FontSize', 9, 'VerticalAlignment', 'middle'); end, end
            xlim(ax4, [0 max(F.mae30) * 1.45]); ylim(ax4, [0.4 nf + 0.6]); xlabel(ax4, 'median abs. error (s)'); title(ax4, {'last 30 % of fitted trials'}, 'FontWeight', 'normal');
        otherwise
            error('ttPlotSessionFit:branch', 'unknown branch %s', br);
    end
    if string(o.outDir) ~= ""
        fn = fullfile(o.outDir, R.session + "_" + br + ".png"); print(f, '-dpng', sprintf('-r%d', o.resolution), fn); close(f); files(end+1, 1) = fn; %#ok<AGROW>
    end
end
end

function f = newFig(vis, pos)
f = figure('Visible', vis, 'Color', 'w', 'Position', pos);
set(f, 'DefaultAxesFontName', 'Arial', 'DefaultAxesFontSize', 11, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off', 'DefaultAxesLineWidth', 1);
end

function [hh, lb] = licks(ax, t, ymax)
% lick times, removed trials, delay steps and the start of the last 30 % of the fitted trials
hold(ax, 'on'); x = t.trialNum; rm = t.dropped & t.cued;
if any(t.dropped), xd = max(x(t.dropped)); patch(ax, [min(x) - 0.5, xd + 0.5, xd + 0.5, min(x) - 0.5], [0 0 ymax ymax], [0.93 0.93 0.93], 'EdgeColor', 'none'); end
hh = plot(ax, x(t.fitted), t.lickTime(t.fitted), '.', 'Color', [0.55 0.55 0.55], 'MarkerSize', 9); lb = {'lick time'};
if any(rm), hh(end+1) = plot(ax, x(rm), t.lickTime(rm), 'o', 'Color', [0.6 0.6 0.6], 'MarkerSize', 3.5); lb{end+1} = 'removed trial'; end
hh(end+1) = stairs(ax, x, t.delay, 'k-', 'LineWidth', 1); lb{end+1} = 'delay required for reward';
k0 = min(x(t.last30)); if ~isempty(k0), xline(ax, k0 - 0.5, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2); end
ylim(ax, [0 ymax]); xlim(ax, [min(x) - 1, max(x) + 1]);
end

function h = curve(ax, t, y, varargin)
% a per-trial quantity drawn as one line through the trials where it is defined
ok = isfinite(y); h = plot(ax, t.trialNum(ok), y(ok), varargin{:});
end

function h = density(ax, x, C)
% histogram of lick times with the fitted density and its components
hold(ax, 'on'); xm = C.x(end);
histogram(ax, x(x <= xm), linspace(0, xm, 31), 'Normalization', 'pdf', 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'none');
h = plot(ax, C.x, C.total, 'k-', C.x, C.timed, '--', C.x, C.early, '--', 'LineWidth', 1.4); h(2).Color = [0.2 0.45 0.8]; h(3).Color = [0.85 0.2 0.1];
xlim(ax, [0 xm]); xlabel(ax, 'lick time (s)'); ylabel(ax, 'density (1/s)');
end

function sc = scatterColumn(f, n)
% n square axes stacked in the right column of the figure
h = min(0.8 / n - 0.06, 0.32); gap = (0.86 - n * h) / max(n, 1);
sc = gobjects(n, 1); for k = 1:n, sc(k) = axes(f, 'Position', [0.75 0.95 - k * (h + gap) + gap * 0.25, 0.2, h]); end
end

function scatterPanel(ax, t, pred, name, col, xlab)
% predicted against observed lick time on the last 30 % of the fitted trials
hold(ax, 'on'); m = t.last30 & isfinite(pred); ymax = max([prctile(t.lickTime(m), 99), prctile(pred(m), 99), 0.1]) * 1.1;
plot(ax, pred(m), t.lickTime(m), '.', 'Color', col, 'MarkerSize', 8); plot(ax, [0 ymax], [0 ymax], 'k:');
axis(ax, [0 ymax 0 ymax]); axis(ax, 'square'); rs = 'constant prediction'; if sum(m) > 5 && std(pred(m)) > 1e-9, rs = sprintf('r = %.2f', corr(pred(m), t.lickTime(m))); end
title(ax, {name, sprintf('%s, median abs. error = %.2f s', rs, median(abs(pred(m) - t.lickTime(m))))}, 'FontWeight', 'normal', 'FontSize', 10, 'Interpreter', 'none');
ylabel(ax, 'observed (s)'); if xlab, xlabel(ax, 'predicted lick time (s)'); end
end
