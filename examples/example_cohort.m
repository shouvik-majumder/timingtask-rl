%EXAMPLE_COHORT  Hierarchical regressions of lick time on a simulated cohort with two lines and two groups per line.
%
%   Runs in about one minute. Outputs go to <repo>/output/cohort.
root = ttSetup(); outDir = fullfile(root, 'output', 'cohort');

% 1. data: 24 simulated animals, lines L1 and L2, groups <line>_wt and <line>_mut, 11 sessions each.
%    Line L1 carries a group effect in the phases delayLate and fixed (intercept +0.6 log s,
%    coefficient of the previous outcome -0.08). Line L2 carries none.
D = ttHierSimulate('nAnimals', 24, 'nTrials', 250, 'seed', 1);
disp(D.sessions(1:11, {'animal', 'session', 'phase', 'group', 'line', 'nCued'}));

% 2. static hierarchical regression: per-session coefficients with an animal level and
%    session-level fixed effects (phase, log session index, stage index, days since the previous session)
fit = ttHierFit(D, 'regressors', "history+preCue+within", 'fixedEffects', "phase+session");
disp(fit.fixed(fit.fixed.coef == "logLick1", :));
disp(fit.variance(1:5, :));

% 3. per-trial predictions and the per-session coefficient table
[P, S] = ttHierPredict(D, fit);
fprintf('static fit: %d design rows, mean log density %.3f nats per trial, median absolute error %.3f s\n', height(P), mean(P.logLik), median(abs(P.pred - P.lickTime)));
C = ttHierCoefTable(fit);
disp(C(1:4, {'animal', 'session', 'phase', 'intercept', 'intercept_sd', 'logLick1', 'reward1', 'sigma', 'pi', 'lambda'}));

% 4. random-walk intercept within the session
dyn = ttHierDyn(D, fit, 'maxIter', 40);
disp(dyn.step);

% 5. group x phase fixed effects with a permutation test over the animals of each line. Row
%    weights and variance components are those of the fit of step 2, for the observed labels and
%    for every permutation draw.
G = ttHierGroupTest(D, fit, 'pairs', ["L1_mut", "L1_wt"; "L2_mut", "L2_wt"], 'stratum', "line", 'nPerm', 500);
disp(G.tests(G.tests.phase == "all" & ismember(G.tests.coef, ["all", "intercept", "reward1"]), :));
E = G.effects(ismember(G.effects.coef, ["intercept", "reward1"]), {'groupA', 'groupB', 'phase', 'coef', 'estimate', 'lo95', 'hi95', 'pPerm'});
disp(E);
fig = ttHierPlot(G, 'coefficients', ["intercept", "logLick1", "reward1"]);
if ~exist(outDir, 'dir'), mkdir(outDir); end
print(fig, '-dpng', '-r130', fullfile(outDir, 'groupEffects_lag1.png')); close(fig);

% 6. the same steps in one call, with tables written to outDir. The group labels are supplied as
%    a table and joined to the sessions by animal.
A = unique(D.sessions(:, {'animal', 'group', 'line'}));
H = ttFitCohort(D, outDir, 'groups', A, 'pairs', ["L1_mut", "L1_wt"; "L2_mut", "L2_wt"], 'groupOptions', {'stratum', "line", 'nPerm', 500}, ...
    'dynOptions', {'maxIter', 40}, 'plot', true, 'verbose', false);
disp(H.summary);
disp(H.files);

% 7. one animal: session random effects only
D1 = struct('trials', D.trials(D.trials.animal == "SIM01", :), 'sessions', D.sessions(D.sessions.animal == "SIM01", :));
fit1 = ttHierFit(D1, 'fixedEffects', "phase", 'verbose', false);
disp(fit1.fixed(fit1.fixed.coef == "intercept", :));
