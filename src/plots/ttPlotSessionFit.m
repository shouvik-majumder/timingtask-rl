function files = ttPlotSessionFit(R, varargin)
%TTPLOTSESSIONFIT  Figures of one session fitted by ttFitSessionAll or ttFitAnimalAll: overview, densities, single-trial prediction, calibration, coefficients.
%
%   files = ttPlotSessionFit(R)
%   files = ttPlotSessionFit(R, 'outDir', d, 'branches', ["overview", "density", "prediction", "scores", "pit", "coef"], 'resolution', 140)
%
%   R is the output of ttFitSessionAll (or one element of ttFitAnimalAll's R.sessions, or the R
%   variable of a saved <session>_fits.mat). Trials are placed by trialNum. Lick-time panels show
%   the lick times of the fitted trials (dots), the trials removed by 'dropFirst' (open circles on
%   a grey band), the required delay (black steps) and, for the scoring modes "split" and "both",
%   the start of the scored trials (dotted line, with a legend entry). Model quantities are drawn
%   through the fitted trials (whole-session fit).
%   Scatter panels and scores follow the scoring mode of the fit (R.fits.scoring, ttFitSessionAll
%   'scoring'), which the figure titles state:
%     "split", "both"  predictions of the fit on the first 70 % of the fitted trials for the scored
%                      trials of the last 30 % (R.split)
%     "none"           predictions of the whole-session fit for the last 30 % of the fitted trials
%     "shuffle"        predictions of the whole-session fit for all fitted trials
%   Default figures
%     overview    one panel per model family (policy models, static regressions, dynamic
%                 regressions): lick times by trial with the required delay and, per model, the
%                 median of the timed component (policy), the predicted median (static
%                 regression), or the bias term as a lick time (dynamic regression, solid: from
%                 earlier trials, dashed: given all trials of the session)
%     density     per model: histogram of the lick times of the fitted trials (density, 1/s) and
%                 the mean over the trials of the fitted or predictive density (R.density)
%     prediction  per model: observed lick time (s) against the predicted median (s) on the scored
%                 trials, linear axes. The x axis spans the predicted medians of the panel, the y
%                 axis the observed lick times. Thick line: median observed lick time in tenths
%                 of the predicted median. Dotted line: identity, where it lies inside the panel.
%                 Title: correlation r of the log values. A model with a constant prediction has
%                 one marker at the median observed lick time.
%     scores      two panels with one row per model: mean log density of the lick time (lpd30, or
%                 lpdAll for "shuffle", log 1/s) and r of log predicted median with log lick time
%                 (rLog30 or rLogAll). Filled circles: the session. Open circles: mean over the
%                 shuffled copies, when the fit has them. A model whose predicted median is the
%                 same on every trial has no correlation, and its row carries the text
%                 "constant prediction".
%     pit         per model: histogram of the model CDF at the observed lick times of the fitted
%                 trials. The histogram is flat (dotted line) when the predicted distribution
%                 matches the lick times.
%     coef        coefficients with +-1.96 SD: history weights of the timed location of the
%                 policy models, history coefficients of the static and of the dynamic
%                 regressions, and the covariate coefficients of every model that has them
%   Further figures ('branches')
%     dist     per fit (session, then each delay block): histogram of lick times (density, 1/s) with
%              the fitted density and its timed and early components
%     rl       lick times with the timed median of each policy model, P(early component) (dots:
%              posterior probability given the lick, lines: the model's weight of the early
%              component), the step of the timed intercept after each trial (log s), and per model
%              the predicted median against the observed lick time on the scored trials
%     reg      per regression: lick times with the prediction from earlier trials and the bias term
%              as a lick time (s), and predicted against observed lick time on the scored trials
%     summary  lick times with the timed medians and the regression bias terms, the session's
%              lick-time distribution, P(early component) from each branch, and the median absolute
%              error of every model on the last 30 % of the fitted trials (mae30)
%   With 'outDir' the figures are printed to <outDir>/<session>_<branch>.png and closed, and files
%   lists the PNG paths. Without it the figures stay open and files is empty.
p = inputParser; p.addParameter('outDir', '', @(x) ischar(x) || isstring(x)); p.addParameter('branches', ["overview", "density", "prediction", "scores", "pit", "coef"], @(x) isstring(x) || iscellstr(x));
p.addParameter('resolution', 140, @isnumeric); p.parse(varargin{:}); o = p.Results;
vis = 'on'; if string(o.outDir) ~= "", vis = 'off'; if ~exist(o.outDir, 'dir'), mkdir(o.outDir); end, end
t = R.trials; files = strings(0, 1); nR = numel(R.rl); nG = numel(R.reg); nK = 0; if isfield(R, 'sreg'), nK = numel(R.sreg); end
cR = [0.35 0.35 0.35; 0.2 0.45 0.8; 0.85 0.2 0.1]; if nR > 3, cR = lines(nR); end
cG = [0.95 0.6 0.1; 0.55 0.25 0.7; 0.2 0.6 0.3]; if nG > 3, cG = lines(nG); end
lm = prctile(t.lickTime(t.cued), 98) * 1.15; ymax = max(lm, min(max(t.delay(t.cued)) * 1.1, 2 * lm)); ttl = sprintf('%s, %d trials, %d fitted', R.session, height(t), sum(t.fitted));
if R.settings.dropFirst > 0, ttl = sprintf('%s, first %d trials removed', ttl, R.settings.dropFirst); end
sc = scoring(R);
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
            ax = axes(f, 'Position', [0.06 0.56 0.6 0.32]); [hh, lb] = licks(ax, t, ymax, sc.first);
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
            axs = scatterColumn(f, nR);
            for k = 1:nR, [y, pr] = scored(R, sc, "rl_" + R.rl(k).label + "_predMedian", "rl_" + R.rl(k).label + "_pred"); scatterPanel(axs(k), y, pr, char(R.rl(k).label), cR(k, :), k == nR); end
            annotation(f, 'textbox', [0.68 0.005 0.31 0.04], 'String', sc.where, 'EdgeColor', 'none', 'FontSize', 9, 'HorizontalAlignment', 'center', 'Interpreter', 'none');
        case "reg"
            if nG == 0, continue; end
            f = newFig(vis, [50 50 1500 360 * nG + 90]); hRow = 0.84 / nG;
            for k = 1:nG
                y0 = 0.07 + (nG - k) * hRow; L = "reg_" + R.reg(k).label + "_";
                ax = axes(f, 'Position', [0.06 y0 0.6 hRow * 0.7]); [hh, lb] = licks(ax, t, ymax, sc.first);
                hh(end+1) = curve(ax, t, t.(L + "pred"), '-', 'Color', [0.2 0.45 0.8], 'LineWidth', 0.8); %#ok<AGROW>
                hh(end+1) = curve(ax, t, t.(L + "bias"), '-', 'Color', [0.8 0.1 0.1], 'LineWidth', 2.2); %#ok<AGROW>
                legend(ax, hh, [lb, {'prediction from earlier trials', 'bias (median of timed licks at average history)'}], 'Location', 'northoutside', 'NumColumns', 3, 'Box', 'off', 'FontSize', 10, 'AutoUpdate', 'off');
                ylabel(ax, 'lick time (s)'); if k == nG, xlabel(ax, 'trial'); end
                text(ax, 0.995, 0.97, char(R.reg(k).label), 'Units', 'normalized', 'Interpreter', 'none', 'FontSize', 11, 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
                as = axes(f, 'Position', [0.74 y0 0.2 hRow * 0.7]); [y, pr] = scored(R, sc, L + "pred", L + "pred"); scatterPanel(as, y, pr, char(R.reg(k).label), [0.3 0.3 0.3], true);
            end
            sgtitle(f, sprintf('%s. Scatter: %s', ttl, sc.where), 'FontSize', 12, 'Interpreter', 'none');
        case "summary"
            f = newFig(vis, [50 50 1600 920]);
            ax = axes(f, 'Position', [0.05 0.55 0.62 0.3]); [hh, lb] = licks(ax, t, ymax, sc.first);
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
            xlim(ax4, [0 max(F.mae30) * 1.45]); ylim(ax4, [0.4 nf + 0.6]); xlabel(ax4, 'median abs. error (s)'); title(ax4, sc.short, 'FontWeight', 'normal', 'FontSize', 9);
        case "overview"
            fam = ["rl", "sreg", "reg"]; fam = fam([nR, nK, nG] > 0); np = max(numel(fam), 1); f = newFig(vis, [50 50 1300 270 * np + 110]);
            for i = 1:np
                ax = subplot(np, 1, i); [hh, lb] = licks(ax, t, ymax, sc.first); tl = 'lick times';
                if ~isempty(fam)
                    switch fam(i)
                        case "rl"
                            c = palette(nR); tl = 'policy models: median of the timed component';
                            for k = 1:nR, hh(end+1) = curve(ax, t, t.("rl_" + R.rl(k).label + "_timedMedian"), '-', 'Color', c(k, :), 'LineWidth', 1.5); lb{end+1} = char(R.rl(k).label); end %#ok<AGROW>
                        case "sreg"
                            c = palette(nK); tl = 'static regressions: predicted median';
                            for k = 1:nK, hh(end+1) = curve(ax, t, t.("sreg_" + R.sreg(k).label + "_pred"), '-', 'Color', c(k, :), 'LineWidth', 0.9); lb{end+1} = char(R.sreg(k).name); end %#ok<AGROW>
                        case "reg"
                            c = palette(nG); tl = 'dynamic regressions: bias term as a lick time (solid: from earlier trials, dashed: given all trials)';
                            for k = 1:nG
                                L = "reg_" + R.reg(k).label + "_"; hh(end+1) = curve(ax, t, t.(L + "bias"), '-', 'Color', c(k, :), 'LineWidth', 1.5); lb{end+1} = char(R.reg(k).label); %#ok<AGROW>
                                if ismember(L + "biasSmooth", t.Properties.VariableNames), curve(ax, t, t.(L + "biasSmooth"), '--', 'Color', c(k, :), 'LineWidth', 1.2); end
                            end
                    end
                end
                legend(ax, hh, lb, 'Location', 'eastoutside', 'Box', 'off', 'FontSize', 9, 'Interpreter', 'none', 'AutoUpdate', 'off'); ylabel(ax, 'lick time (s)'); title(ax, tl, 'FontWeight', 'normal', 'FontSize', 11);
                if i == np, xlabel(ax, 'trial'); end
            end
            sgtitle(f, ttl, 'FontSize', 12, 'Interpreter', 'none');
        case "density"
            Mo = modelList(R); Mo = Mo(arrayfun(@(c) ismember(c, R.density.Properties.VariableNames) && any(isfinite(R.density.(c))), Mo.dens), :); nm = height(Mo);
            nc = min(nm, 4); nr = ceil(nm / nc); f = newFig(vis, [50 50 330 * nc + 60, 290 * nr + 70]); x = t.lickTime(t.fitted); xm = R.density.x(end);
            for i = 1:nm
                ax = subplot(nr, nc, i); hold(ax, 'on'); histogram(ax, x(x <= xm), linspace(0, xm, 31), 'Normalization', 'pdf', 'FaceColor', [0.78 0.78 0.78], 'EdgeColor', 'none');
                plot(ax, R.density.x, R.density.(Mo.dens(i)), 'k-', 'LineWidth', 1.5); xlim(ax, [0 xm]); title(ax, Mo.name(i), 'FontWeight', 'normal', 'FontSize', 10, 'Interpreter', 'none');
                if i > nm - nc, xlabel(ax, 'lick time (s)'); end, if mod(i, nc) == 1 || nc == 1, ylabel(ax, 'density (1/s)'); end
            end
            sgtitle(f, sprintf('%s: observed (grey) and fitted (black) lick-time density', R.session), 'FontSize', 12, 'Interpreter', 'none');
        case "prediction"
            Mo = modelList(R); Mo = Mo(Mo.pred ~= "", :); nm = height(Mo); if nm == 0, continue; end
            nc = min(nm, 4); nr = ceil(nm / nc); f = newFig(vis, [50 50 340 * nc + 60, 340 * nr + 90]);
            for i = 1:nm
                ax = subplot(nr, nc, i); hold(ax, 'on'); [y, pr] = scored(R, sc, Mo.pred(i), Mo.spred(i));
                if isempty(y), axis(ax, 'off'); title(ax, {char(Mo.name(i)), 'not fitted'}, 'FontWeight', 'normal', 'FontSize', 10, 'Interpreter', 'none'); continue; end
                plot(ax, pr, y, '.', 'Color', [0.6 0.6 0.6], 'MarkerSize', 7); yl = [0, max(y) * 1.05]; cst = numel(y) <= 5 || std(log(pr)) < 1e-9; rs = 'constant prediction';
                if cst
                    xl = median(pr) * [0.9 1.1]; plot(ax, median(pr), median(y), 'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
                else
                    xl = [min(pr), max(pr)] + 0.05 * (max(pr) - min(pr)) * [-1 1]; rs = sprintf('r of logs = %.2f', corr(log(pr), log(y)));
                    nb = min(10, floor(numel(y) / 5)); [~, od] = sort(pr); g = ceil((1:numel(y))' * nb / numel(y)); xb = accumarray(g, pr(od), [nb 1], @median); yb = accumarray(g, y(od), [nb 1], @median);
                    if nb >= 2, plot(ax, xb, yb, '-o', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 4, 'LineWidth', 2.2); end
                end
                d = [max(xl(1), yl(1)), min(xl(2), yl(2))]; if d(1) < d(2), plot(ax, d, d, 'k:', 'LineWidth', 1); end
                xlim(ax, xl); ylim(ax, yl); title(ax, {char(Mo.name(i)), sprintf('%s, n = %d', rs, numel(y))}, 'FontWeight', 'normal', 'FontSize', 10, 'Interpreter', 'none');
                xlabel(ax, 'predicted median (s)'); if mod(i, nc) == 1 || nc == 1, ylabel(ax, 'observed lick time (s)'); end
            end
            sgtitle(f, {sprintf('%s: %s', R.session, sc.where), 'dots: trials. Thick line: median observed lick time in tenths of the predicted median. Dotted line: identity'}, 'FontSize', 11, 'Interpreter', 'none');
        case "scores"
            Mo = modelList(R); F = R.fits(R.fits.unit == "session", :); [tf, loc] = ismember(Mo.branch + "|" + Mo.label, F.branch + "|" + F.label); Mo = Mo(tf, :); F = F(loc(tf), :); nf = height(F);
            f = newFig(vis, [50 50 1150 90 + 34 * nf + 110]); q = sc.cols; xl = {'log density of the lick time (log 1/s)', 'r of log predicted median with log lick time'}; hs = [];
            for j = 1:2
                ax = axes(f, 'Position', [0.27 + (j - 1) * 0.37, 0.2, 0.3, 0.62]); hold(ax, 'on'); v = F.(q(j)); ok = isfinite(v); u = nan(nf, 1); if sc.shuffled, u = F.(q(j) + "_sh"); end, oku = isfinite(u);
                x0 = min([v(ok); u(oku)]); if j == 2, x0 = min([0; v(ok); u(oku)]); end
                for i = find(ok)', plot(ax, [x0 v(i)], [i i], '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 1); end
                h1 = plot(ax, v(ok), find(ok), 'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 6); set(ax, 'YDir', 'reverse', 'YTick', 1:nf, 'YTickLabel', [], 'TickLabelInterpreter', 'none'); ylim(ax, [0.4 nf + 0.6]);
                if any(oku), h2 = plot(ax, u(oku), find(oku), 'o', 'Color', [0.85 0.2 0.1], 'MarkerFaceColor', 'none', 'MarkerSize', 8, 'LineWidth', 1.2); hs = [h1, h2]; end
                if j == 1, set(ax, 'YTickLabel', Mo.name); end, xlabel(ax, xl{j}); if j == 2, xline(ax, 0, 'k:'); end
                x1 = max([v(ok); u(oku); x0]); if x1 > x0, xlim(ax, [x0 - 0.06 * (x1 - x0), x1 + 0.06 * (x1 - x0)]); end
                if j == 2
                    xa = xlim(ax);
                    for i = find(~ok)'
                        tx = 'constant prediction'; if Mo.pred(i) ~= "", [~, pr] = scored(R, sc, Mo.pred(i), Mo.spred(i)); if numel(pr) <= 5, tx = 'too few scored trials'; elseif std(log(pr)) >= 1e-9, tx = 'not defined'; end, end
                        text(ax, 0.03 * diff(xa), i, tx, 'FontSize', 9, 'Color', [0.4 0.4 0.4], 'VerticalAlignment', 'middle', 'BackgroundColor', 'w', 'Margin', 1);
                    end
                end
            end
            if ~isempty(hs), legend(hs, {'session', sc.shuffleText}, 'Box', 'off', 'FontSize', 9, 'Orientation', 'horizontal', 'Position', [0.3 0.02 0.6 0.05]); end
            sgtitle(f, {sprintf('%s: scores', R.session), sc.where}, 'FontSize', 12, 'Interpreter', 'none');
        case "pit"
            Mo = modelList(R); Mo = Mo(arrayfun(@(c) ismember(c, t.Properties.VariableNames) && any(isfinite(t.(c))), Mo.pit), :); nm = height(Mo); if nm == 0, continue; end
            nc = min(nm, 4); nr = ceil(nm / nc); f = newFig(vis, [50 50 320 * nc + 60, 260 * nr + 70]);
            for i = 1:nm
                ax = subplot(nr, nc, i); hold(ax, 'on'); u = t.(Mo.pit(i)); u = u(t.fitted & isfinite(u));
                histogram(ax, u, 0:0.1:1, 'Normalization', 'pdf', 'FaceColor', [0.6 0.6 0.6], 'EdgeColor', 'w'); yline(ax, 1, 'k:', 'LineWidth', 1.2); xlim(ax, [0 1]);
                title(ax, Mo.name(i), 'FontWeight', 'normal', 'FontSize', 10, 'Interpreter', 'none');
                if i > nm - nc, xlabel(ax, 'model CDF at the lick time'); end, if mod(i, nc) == 1 || nc == 1, ylabel(ax, 'density'); end
            end
            sgtitle(f, sprintf('%s: probability integral transform, fitted trials', R.session), 'FontSize', 12, 'Interpreter', 'none');
        case "coef"
            P = R.params(R.params.unit == "session", :); cvn = erase(ttCovariateNames("all"), "preCue_"); f = newFig(vis, [50 50 1400 900]);
            ih = items(P, "rl", @(q) startsWith(q, "w_z_"), "w_z_"); is = items(P, "sreg", @(q) ~cellfun(@isempty, regexp(cellstr(q), '^coef_[TRI]\d+$', 'once')), "coef_");
            ig = items(P, "reg", @(q) ~cellfun(@isempty, regexp(cellstr(q), '^coef_[TRI]\d+$', 'once')), "coef_");
            ic = [items(P, "rl", @(q) ismember(erase(q, "b_"), cvn) & startsWith(q, "b_"), "b_"), items(P, "sreg", @(q) ismember(erase(q, "coef_"), cvn), "coef_"), items(P, "reg", @(q) ismember(erase(q, "coef_"), cvn), "coef_")];
            coefPanel(subplot(2, 2, 1), ih, 'policy models: history weights of the timed location', 'weight (log s per unit)');
            coefPanel(subplot(2, 2, 2), is, 'static regressions: history coefficients', 'coefficient (log s per unit)');
            coefPanel(subplot(2, 2, 3), ig, 'dynamic regressions: history coefficients after the last trial', 'coefficient (fitting units)');
            coefPanel(subplot(2, 2, 4), ic, 'covariate coefficients', 'coefficient (log s per log unit)');
            sgtitle(f, sprintf('%s: coefficients with 1.96 SD (T: previous log lick time, R: previous reward)', R.session), 'FontSize', 12, 'Interpreter', 'none');
        otherwise
            error('ttPlotSessionFit:branch', 'unknown branch %s', br);
    end
    if string(o.outDir) ~= ""
        fn = fullfile(o.outDir, R.session + "_" + br + ".png"); print(f, '-dpng', sprintf('-r%d', o.resolution), fn); close(f); files(end+1, 1) = fn; %#ok<AGROW>
    end
end
end

function c = palette(n)
% n colours that stay distinct in greyscale and for colour-vision deficiencies
c = [0 0.45 0.70; 0.84 0.37 0; 0 0.62 0.45; 0.80 0.47 0.65; 0.90 0.62 0; 0.34 0.71 0.91; 0.45 0.45 0.45; 0 0 0];
c = c(mod((1:max(n, 1)) - 1, size(c, 1)) + 1, :);
end

function Mo = modelList(R)
% one row per model of the session: branch, label, name (for titles), pred (column of the predicted median in
% R.trials), spred (its column in R.split), pit (column of the model CDF at the lick time), dens (column of R.density)
b = "dist"; l = string(R.dist.family); nm = "distribution (" + string(R.dist.family) + ")"; pr = ""; sp = ""; pit = "dist_pit"; dn = "dist";
for k = 1:numel(R.rl), L = "rl_" + R.rl(k).label; b(end+1) = "rl"; l(end+1) = R.rl(k).label; nm(end+1) = "policy: " + R.rl(k).label; pr(end+1) = L + "_predMedian"; sp(end+1) = L + "_pred"; pit(end+1) = L + "_pit"; dn(end+1) = L; end %#ok<AGROW>
if isfield(R, 'sreg'), for k = 1:numel(R.sreg), L = "sreg_" + R.sreg(k).label; b(end+1) = "sreg"; l(end+1) = R.sreg(k).label; nm(end+1) = "static regression: " + R.sreg(k).label; pr(end+1) = L + "_pred"; sp(end+1) = L + "_pred"; pit(end+1) = L + "_pit"; dn(end+1) = L; end, end %#ok<AGROW>
for k = 1:numel(R.reg), L = "reg_" + R.reg(k).label; b(end+1) = "reg"; l(end+1) = R.reg(k).label; nm(end+1) = "dynamic regression: " + R.reg(k).label; pr(end+1) = L + "_pred"; sp(end+1) = L + "_pred"; pit(end+1) = L + "_pit"; dn(end+1) = L; end %#ok<AGROW>
Mo = table(b', l', nm', pr', sp', pit', dn', 'VariableNames', {'branch', 'label', 'name', 'pred', 'spred', 'pit', 'dens'});
end

function sc = scoring(R)
% scoring mode of the fit and the texts that state it. A result without the column scoring has the mode "none".
md = "none"; if ismember('scoring', R.fits.Properties.VariableNames), md = R.fits.scoring(1); end
sc = struct('mode', md, 'split', ismember(md, ["split", "both"]) && isfield(R, 'split') && ~isempty(R.split), 'cols', ["lpd30", "rLog30"], 'shuffled', false, 'shuffleText', '');
if md == "shuffle", sc.cols = ["lpdAll", "rLogAll"]; end
if ismember(md, ["shuffle", "both"]) && any(R.fits.nShuffle > 0)
    sc.shuffled = true; sc.shuffleText = sprintf('shuffled copies (%s, mean of %d)', R.settings.shuffle, max(R.fits.nShuffle));
end
sc.first = []; if sc.split, sc.first = min(R.split.trialNum(R.split.scored)); end
if sc.split, sc.where = 'scored trials of the last 30 % of the fitted trials, models fitted on the first 70 %'; sc.short = {'last 30 % of fitted trials,', 'fit on the first 70 %'};
elseif md == "shuffle", sc.where = 'all fitted trials, models fitted on all fitted trials'; sc.short = {'last 30 % of fitted trials,', 'fit on all fitted trials'};
else, sc.where = 'last 30 % of the fitted trials, models fitted on all fitted trials'; sc.short = {'last 30 % of fitted trials,', 'fit on all fitted trials'}; end
end

function [y, pr] = scored(R, sc, col, scol)
% observed lick times and predicted medians of the scored trials of the scoring mode
if sc.split && ismember(scol, R.split.Properties.VariableNames)
    pr = R.split.(scol); m = R.split.scored & isfinite(pr) & pr > 0; y = R.split.lickTime(m);
else
    t = R.trials; pr = t.(col); m = t.last30; if sc.mode == "shuffle", m = t.fitted; end, m = m & isfinite(pr) & pr > 0; y = t.lickTime(m);
end
pr = pr(m);
end

function it = items(P, branch, pick, prefix)
% coefficient groups of one branch: per model label the parameters selected by pick, with value and SD
it = struct('name', {}, 'params', {}, 'value', {}, 'sd', {}); P = P(P.branch == branch, :); if ~ismember('label', P.Properties.VariableNames), return; end
for lb = unique(P.label, 'stable')'
    q = P(P.label == lb, :); m = pick(q.param); if ~any(m), continue; end
    it(end+1) = struct('name', branch + " " + lb, 'params', extractAfter(q.param(m), strlength(prefix))', 'value', q.value(m)', 'sd', q.sd(m)'); %#ok<AGROW>
end
end

function coefPanel(ax, it, ttl, ylab)
% points with 1.96 SD bars, one colour per model, one position per coefficient
hold(ax, 'on'); title(ax, ttl, 'FontWeight', 'normal', 'FontSize', 11);
if isempty(it), text(ax, 0.5, 0.5, 'no model with these coefficients', 'Units', 'normalized', 'HorizontalAlignment', 'center', 'Color', [0.3 0.3 0.3]); set(ax, 'XTick', [], 'YTick', []); return; end
allp = unique([it.params], 'stable'); n = numel(it); c = palette(n); h = gobjects(n, 1);
for i = 1:n
    [~, x] = ismember(it(i).params, allp); x = x + (i - (n + 1) / 2) * 0.6 / n; e = 1.96 * it(i).sd; e(~isfinite(e)) = 0;
    h(i) = errorbar(ax, x, it(i).value, e, 'o', 'Color', c(i, :), 'MarkerFaceColor', c(i, :), 'CapSize', 0, 'LineWidth', 1.2, 'MarkerSize', 5);
end
yline(ax, 0, 'k:'); set(ax, 'XTick', 1:numel(allp), 'XTickLabel', allp, 'TickLabelInterpreter', 'none'); xlim(ax, [0.4, numel(allp) + 0.6]); xtickangle(ax, 30);
legend(ax, h, {it.name}, 'Box', 'off', 'Interpreter', 'none', 'Location', 'best', 'FontSize', 9); ylabel(ax, ylab);
end

function f = newFig(vis, pos)
f = figure('Visible', vis, 'Color', 'w', 'Position', pos);
set(f, 'DefaultAxesFontName', 'Arial', 'DefaultAxesFontSize', 11, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off', 'DefaultAxesLineWidth', 1, ...
    'DefaultAxesXColor', 'k', 'DefaultAxesYColor', 'k', 'DefaultAxesXGrid', 'off', 'DefaultAxesYGrid', 'off', 'DefaultAxesColor', 'w');
end

function [hh, lb] = licks(ax, t, ymax, k0)
% lick times, removed trials, delay steps and, when k0 is given, the first scored trial of the fit on the first 70 %
hold(ax, 'on'); x = t.trialNum; rm = t.dropped & t.cued;
if any(t.dropped), xd = max(x(t.dropped)); patch(ax, [min(x) - 0.5, xd + 0.5, xd + 0.5, min(x) - 0.5], [0 0 ymax ymax], [0.93 0.93 0.93], 'EdgeColor', 'none'); end
hh = plot(ax, x(t.fitted), t.lickTime(t.fitted), '.', 'Color', [0.55 0.55 0.55], 'MarkerSize', 9); lb = {'lick time'};
if any(rm), hh(end+1) = plot(ax, x(rm), t.lickTime(rm), 'o', 'Color', [0.6 0.6 0.6], 'MarkerSize', 3.5); lb{end+1} = 'removed trial'; end
hh(end+1) = stairs(ax, x, t.delay, 'k-', 'LineWidth', 1); lb{end+1} = 'delay required for reward';
if ~isempty(k0), hh(end+1) = plot(ax, [k0 k0] - 0.5, [0 ymax], ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2); lb{end+1} = 'start of the scored trials'; end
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

function scatterPanel(ax, y, pred, name, col, xlab)
% predicted against observed lick time on the scored trials
hold(ax, 'on'); if isempty(y), axis(ax, 'off'); title(ax, {name, 'not fitted'}, 'FontWeight', 'normal', 'FontSize', 10, 'Interpreter', 'none'); return; end
ymax = max([prctile(y, 99), prctile(pred, 99), 0.1]) * 1.1;
plot(ax, pred, y, '.', 'Color', col, 'MarkerSize', 8); plot(ax, [0 ymax], [0 ymax], 'k:');
axis(ax, [0 ymax 0 ymax]); axis(ax, 'square'); rs = 'constant prediction'; if numel(y) > 5 && std(pred) > 1e-9, rs = sprintf('r = %.2f', corr(pred, y)); end
title(ax, {name, sprintf('%s, median abs. error = %.2f s', rs, median(abs(pred - y)))}, 'FontWeight', 'normal', 'FontSize', 10, 'Interpreter', 'none');
ylabel(ax, 'observed (s)'); if xlab, xlabel(ax, 'predicted lick time (s)'); end
end
