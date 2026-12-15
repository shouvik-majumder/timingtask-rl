function H = ttFitCohort(D, outDir, varargin)
%TTFITCOHORT  Hierarchical static and dynamic regressions of lick time on a dataset, with result tables and an optional group test.
%
%   H = ttFitCohort(D)
%   H = ttFitCohort(D, outDir)
%   H = ttFitCohort(D, outDir, 'fitOptions', {'regressors', "history+within"}, 'dynamic', true, 'dynOptions', {'maxIter', 60}, ...
%                   'groups', G, 'pairs', ["Het", "WT"], 'groupOptions', {'nPerm', 1000}, 'plot', false, 'verbose', true)
%
%   D is a dataset structure (ttBuildDataset) with one or more animals. Steps:
%     1. ttHierFit(D, fitOptions{:})          static hierarchical regression
%     2. ttHierDyn(D, static, dynOptions{:})  the variant with a random-walk intercept ('dynamic',
%                                             default true, noise "mix" only)
%     3. ttHierPredict on both fits           per-trial predictions
%     4. ttHierGroupTest(D, static, 'pairs', pairs, groupOptions{:}) when 'pairs' is given.
%        'groups' is an optional table with the columns animal and group (and others, for example
%        a stratum column) that is joined to D.sessions by animal and replaces columns of the same
%        name. The group labels enter step 4 only.
%
%   Output H
%     H.static, H.dynamic   fit structures (ttHierFit, ttHierDyn. H.dynamic = [] when not fitted)
%     H.sessions            per-session coefficient table of the static fit (ttHierCoefTable)
%     H.sessionsDyn         the same for the dynamic fit (coefficients after the last fitting row)
%     H.trials              one row per trial of D.trials, keyed by session and trialNum: animal,
%                           session, trialNum, lickTime, and hier_<q> (static) and hierDyn_<q>
%                           (dynamic) for the columns q of ttHierPredict (inFit, pred, predTimed,
%                           mu, sd, w, rate, qExp, logLik, cdf, and bias, biasSD for the dynamic
%                           fit). NaN on trials without a design row.
%     H.fixed               fixed effects: coef, term, estimate, se, lo95, hi95 (static) and
%                           estimateDyn
%     H.variance            random-effect SDs in long format: model ("static", "dynamic"),
%                           parameter (coefficient, logSigma, logitPi, logLambda, logScale or
%                           intercept step), level ("upper", "session", "trial"), phase ("all" or a
%                           phase), sd (log s, log s per SD, or log units of the scale parameter)
%     H.scale               phase effects of the scale parameters: model, phase, logSigma, logitPi,
%                           logLambda (or logScale, nu), and stepSD (dynamic, log s per trial)
%     H.group               output of ttHierGroupTest ([] without 'pairs')
%     H.summary             table: model, nSessions, nRows, nFitRows, llFit, llHeldOut (mean log
%                           predictive density of lick time, nats per trial), nIter, seconds
%     H.files, H.options
%   With outDir: hier_sessions.csv, hierDyn_sessions.csv, hier_trials.csv, hier_fixed.csv,
%   hier_variance.csv, hier_scale.csv, hier_summary.csv, hier_groupEffects.csv, hier_groupTests.csv,
%   hier_fits.mat (variable H), and with 'plot' hier_fixed.png and hier_groupEffects.png (ttHierPlot).
%
%   See also ttHierFit, ttHierDyn, ttHierPredict, ttHierGroupTest, ttHierCoefTable, ttHierPlot.
if nargin < 2, outDir = ''; end
p = inputParser; p.addParameter('fitOptions', {}, @iscell); p.addParameter('dynamic', true, @islogical); p.addParameter('dynOptions', {}, @iscell); p.addParameter('groups', table(), @istable);
p.addParameter('pairs', strings(0, 2), @(x) isstring(x) || iscellstr(x)); p.addParameter('groupOptions', {}, @iscell); p.addParameter('plot', false, @islogical); p.addParameter('verbose', true, @islogical);
p.parse(varargin{:}); o = p.Results; outDir = char(outDir); vb = {'verbose', o.verbose};
if ~isempty(o.groups)
    Gt = o.groups; Gt.animal = string(Gt.animal); [tf, loc] = ismember(lower(string(D.sessions.animal)), lower(Gt.animal));
    for c = string(Gt.Properties.VariableNames)
        if c == "animal", continue; end
        v = Gt.(c); if isnumeric(v) || islogical(v), col = nan(height(D.sessions), 1); v = double(v); else, col = repmat("", height(D.sessions), 1); v = string(v); end
        col(tf) = v(loc(tf)); D.sessions.(c) = col;
    end
end
t0 = tic; st = ttHierFit(D, vb{:}, o.fitOptions{:}); tS = toc(t0); Ps = ttHierPredict(D, st); dy = []; Pd = []; tD = NaN;
if o.dynamic && st.options.noise == "mix", t0 = tic; dy = ttHierDyn(D, st, vb{:}, o.dynOptions{:}); tD = toc(t0); Pd = ttHierPredict(D, dy); end
% per-trial table in the row order of D.trials
T = D.trials(:, {'animal', 'session', 'trialNum', 'lickTime'}); T.animal = string(T.animal); T.session = string(T.session); key = T.session + "|" + T.trialNum;
T = addCols(T, key, Ps, "hier_"); if ~isempty(Pd), T = addCols(T, key, Pd, "hierDyn_"); end
% fixed effects, variance components, scale parameters
fixed = st.fixed; V = varTable(st, "static"); sc = st.scale.phase; sc = addvars(sc, repmat("static", height(sc), 1), 'Before', 1, 'NewVariableNames', 'model'); sc.stepSD = nan(height(sc), 1);
smry = table("static", height(st.sessions), st.nRows, st.nFitRows, st.llFit, st.llHeldOut, st.nIter, tS, 'VariableNames', {'model', 'nSessions', 'nRows', 'nFitRows', 'llFit', 'llHeldOut', 'nIter', 'seconds'});
Sd = table();
if ~isempty(dy)
    [~, loc] = ismember(fixed.coef + "|" + fixed.term, dy.fixed.coef + "|" + dy.fixed.term); fixed.estimateDyn = dy.fixed.estimate(loc); V = [V; varTable(dy, "dynamic")];
    s2 = dy.scale.phase; s2 = addvars(s2, repmat("dynamic", height(s2), 1), 'Before', 1, 'NewVariableNames', 'model'); s2.stepSD = dy.step.stepSD; sc = [sc; s2]; Sd = ttHierCoefTable(dy);
    smry = [smry; table("dynamic", height(dy.sessions), dy.nRows, dy.nFitRows, dy.llFit, dy.llHeldOut, dy.nIter, tD, 'VariableNames', smry.Properties.VariableNames)];
end
G = []; if ~isempty(o.pairs), G = ttHierGroupTest(D, st, 'pairs', o.pairs, vb{:}, o.groupOptions{:}); end
H = struct('static', st, 'dynamic', dy, 'sessions', ttHierCoefTable(st), 'sessionsDyn', Sd, 'trials', T, 'fixed', fixed, 'variance', V, 'scale', sc, 'group', G, 'summary', smry, 'files', strings(0, 1), 'options', o);
if ~isempty(outDir)
    if ~exist(outDir, 'dir'), mkdir(outDir); end
    f = @(n) string(fullfile(outDir, n)); files = [f('hier_sessions.csv'); f('hier_trials.csv'); f('hier_fixed.csv'); f('hier_variance.csv'); f('hier_scale.csv'); f('hier_summary.csv')];
    writetable(flat(H.sessions), files(1)); writetable(T, files(2)); writetable(fixed, files(3)); writetable(V, files(4)); writetable(sc, files(5)); writetable(smry, files(6));
    if ~isempty(dy), files(end + 1) = f('hierDyn_sessions.csv'); writetable(flat(Sd), files(end)); end
    if ~isempty(G), files(end + 1) = f('hier_groupEffects.csv'); writetable(G.effects, files(end)); files(end + 1) = f('hier_groupTests.csv'); writetable(G.tests, files(end)); end
    if o.plot
        fig = ttHierPlot(st); files(end + 1) = f('hier_fixed.png'); print(fig, '-dpng', '-r130', files(end)); close(fig);
        if ~isempty(G), fig = ttHierPlot(G); files(end + 1) = f('hier_groupEffects.png'); print(fig, '-dpng', '-r130', files(end)); close(fig); end
    end
    files(end + 1) = f('hier_fits.mat'); H.files = files; save(files(end), 'H', '-v7.3');
end
end
function T = addCols(T, key, P, pre)
% columns of a ttHierPredict table joined to the trial table by session and trialNum
[tf, loc] = ismember(key, P.session + "|" + P.trialNum);
for c = setdiff(string(P.Properties.VariableNames), ["animal", "session", "trialNum", "lickTime", "nu"], 'stable')
    v = nan(height(T), 1); v(tf) = double(P.(c)(loc(tf))); T.(pre + c) = v;
end
end
function V = varTable(fit, model)
% random-effect SDs of a fit in long format
nm = fit.names'; d = numel(nm); V = table(strings(0, 1), strings(0, 1), strings(0, 1), strings(0, 1), zeros(0, 1), 'VariableNames', {'model', 'parameter', 'level', 'phase', 'sd'});
add = @(V, par, lev, ph, sd) [V; table(repmat(model, numel(sd), 1), par, repmat(lev, numel(sd), 1), repmat(ph, numel(sd), 1), sd(:), 'VariableNames', V.Properties.VariableNames)];
if isfield(fit, 'sdUpper'), su = fit.sdUpper'; else, su = fit.variance.sdUpper; end
if any(isfinite(su)), V = add(V, nm, "upper", "all", su); end
if size(fit.sdSession, 1) == 1 && numel(fit.phases) > 1, V = add(V, nm, "session", "all", fit.sdSession'); else, for k = 1:numel(fit.phases), V = add(V, nm, "session", fit.phases(k), fit.sdSession(k, :)'); end, end
if isfield(fit.scale, 'sd')
    s = fit.scale.sd; j = isfinite(s.sdUpper); V = add(V, s.effect(j), "upper", "all", s.sdUpper(j)); j = isfinite(s.sdSession); V = add(V, s.effect(j), "session", "all", s.sdSession(j));
end
if isfield(fit, 'step'), for k = 1:numel(fit.phases), V = add(V, "intercept step", "trial", fit.phases(k), fit.step.stepSD(k)); end, end
assert(d == numel(nm));
end
function T = flat(T)
% matrix columns split into scalar columns for writetable (none are expected in a coefficient table)
for c = string(T.Properties.VariableNames), if isdatetime(T.(c)), T.(c) = string(T.(c), 'yyyy-MM-dd HH:mm:ss'); end, end
end
