%EXAMPLE_RPE_SESSION  Fit policy models with a prediction error on every trial to one session and extract the single-trial prediction errors.
%
%   A reward prediction error (RPE) is the reward of a trial minus the reward that the model
%   expected before the outcome. Three policy models compute one on every trial. They differ in the
%   expected reward:
%     rewardRate   running average of the earlier rewards (policy gradient with a reward-rate baseline)
%     critic       value V learned by a temporal-difference critic (actor-critic)
%     stepValue    action value Q(lick time), which rises from 0 to 1 around the estimated required
%                  delay. The expected reward depends on when the animal licked.
%   The threshold-tracking actor is fitted as a reference. It updates its estimate on the trials
%   whose outcome contradicts it and has no prediction error on the other trials.
%
%   Steps
%     1. settings: session file, output folder, list of models
%     2. fit of the session
%     3. scores of every model next to the static regression
%     4. learning rates with their SD
%     5. per-trial table of prediction errors and expected rewards, saved as CSV
%     6. figures of the prediction errors
%     7. relation of the prediction error to another per-trial signal
%     8. several sessions
%
%   For a new session, edit the lines marked CHANGE in step 1 and replace the stand-in signal of
%   step 7 by the recorded one. The script runs as it is on the recorded example session, in about
%   2 min on one processor core.

%% 1. Settings
root = ttSetup();
file    = fullfile(root, 'data', 'example_session.mat');    % CHANGE: Bpod session file, processed session file, or trial table (.mat, .csv)
outDir  = fullfile(root, 'output', 'example_rpe');          % CHANGE: folder for the results
animal  = "M01";                                            % CHANGE: names written to the tables. For a Bpod file both
session = "M01_s01";                                        %         options can be left out, and the names come from the file

% Policy models, as ttModel argument lists. Every model has a timed and an early lick component
% ('lnexp'), history terms of the previous trial and a learning rule on the timed component
% ('historyLearn'). CHANGE: remove rows to fit fewer models, or add 'nLags', 2 for two previous trials.
base   = {'family', 'lnexp', 'timed', 'historyLearn', 'early', 'fixed'};
models = { ...
    [base, {'signal', 'rate', 'rule', 'pg'}], ...           % rewardRate
    [base, {'signal', 'td',   'rule', 'pg'}], ...           % critic
    [base, {'rule', 'stepq'}], ...                          % stepValue
    [base, {'rule', 'threshold'}]};                         % threshold (reference without a per-trial error)
labels    = ["rewardRate", "critic", "stepValue", "threshold"];   % appear in the column names
rpeModels = labels(1:3);                                    % the models with a prediction error on every trial

%% 2. Fit
% 'models', "rl" fits the policy models and the lick-time distribution. 'staticModels', "mix" adds the
% static regression with two lick components as the reference. Every model is fitted to all trials,
% and a second time to the first 70 % of the trials for the scores on the last 30 %.
R = ttFitSessionAll(file, 'models', "rl", 'policyModels', models, 'policyLabels', labels, 'staticModels', "mix", ...
    'animal', animal, 'session', session, 'outDir', outDir);
% R is also saved to <outDir>/<session>_fits.mat, and R.trials to <session>_trials.csv.

%% 3. Scores of every model next to the static regression
% llPerTrial  log-likelihood per trial of the fit to all trials
% lpd30       log density of the observed lick time on the last 30 % of the trials (held out)
% rLog30      correlation of log predicted with log observed lick time on the last 30 %
% A model is adequate for the extraction of prediction errors when lpd30 and rLog30 are at or above
% the values of the static regression (difference columns at or above 0).
F   = R.fits(R.fits.unit == "session" & ismember(R.fits.branch, ["rl", "sreg"]), {'branch', 'label', 'nParam', 'llPerTrial', 'lpd30', 'rLog30', 'mae30'});
ref = F(F.branch == "sreg", :);
F.lpd30_minusRegression  = F.lpd30 - ref.lpd30(1);
F.rLog30_minusRegression = F.rLog30 - ref.rLog30(1);
disp(F);

%% 4. Learning rates
% One row per learning rate with its posterior SD. alpha_z scales the move of the timed lick time
% after one trial, alpha_v is the learning rate of the critic, and alpha_up is the learning rate of
% the threshold-tracking actor. A learning rate whose SD is as large as its value is weakly
% determined by the session. A learning rate of 0 with SD NaN is at its lower bound: in that session
% the timed lick time does not follow the error. The prediction error of rewardRate is still
% defined then, because its baseline has a fixed step. The value of critic depends on alpha_v,
% which the session does not determine when alpha_z is 0.
P = R.params(R.params.branch == "rl" & startsWith(R.params.param, "alpha"), {'label', 'param', 'value', 'sd'});
disp(P);

%% 5. Per-trial prediction errors
% Columns of R.trials, per model label:
%   rl_<label>_rpe     prediction error of the trial (uses the outcome of the trial)
%   rl_<label>_value   expected reward before the outcome. rewardRate and critic: known before the
%                      trial. stepValue: the value of the lick time of the trial, known at the lick
%   rl_<label>_step    move of the timed lick time after the trial (log s)
%   rl_<label>_timedMedian   median of timed licks before the trial (s)
% Trials that were not fitted (no cue, no lick) hold NaN.
t = R.trials(R.trials.fitted, :);
E = t(:, {'session', 'trialNum', 'bpodTrial', 'lickTime', 'rewarded'});
for L = rpeModels
    E.("rpe_" + L)   = t.("rl_" + L + "_rpe");
    E.("value_" + L) = t.("rl_" + L + "_value");
end
E.step_threshold = t.rl_threshold_step;
% model-free reference: reward minus the mean reward of the previous 10 trials
E.rpe_last10 = double(E.rewarded) - movmean([0; double(E.rewarded(1:end-1))], [9, 0]);
writetable(E, fullfile(outDir, session + "_rpe.csv"));
disp(E(101:106, :));

%% 6. Figures
green = [0.20 0.55 0.30]; grey = [0.45 0.45 0.45]; rw = E.rewarded; nM = numel(rpeModels);

% 6a. prediction error and expected reward by trial, one row per model
fig = figure('Color', 'w', 'Position', [50, 50, 1100, 170 * (nM + 1)]); tl = tiledlayout(fig, nM + 1, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
plot(ax, E.trialNum(~rw), E.lickTime(~rw), '.', 'Color', grey); plot(ax, E.trialNum(rw), E.lickTime(rw), '.', 'Color', green);
plot(ax, t.trialNum, t.rl_rewardRate_timedMedian, 'k-', 'LineWidth', 1.2);
set(ax, 'YScale', 'log'); ylabel(ax, 'lick time (s)'); title(ax, 'lick times (green rewarded, grey unrewarded) and median of timed licks, model rewardRate');
for k = 1:nM
    L = rpeModels(k); ax = nexttile(tl); hold(ax, 'on');
    plot(ax, E.trialNum(~rw), E.("rpe_" + L)(~rw), '.', 'Color', grey); plot(ax, E.trialNum(rw), E.("rpe_" + L)(rw), '.', 'Color', green);
    plot(ax, E.trialNum, E.("value_" + L), 'k-', 'LineWidth', 0.8); yline(ax, 0, ':');
    ylabel(ax, 'reward units'); title(ax, L + ": prediction error (dots) and expected reward (line)");
end
xlabel(ax, 'trial'); exportgraphics(fig, fullfile(outDir, session + "_rpe_by_trial.png"), 'Resolution', 150);

% 6b. prediction error against lick time. The error of stepValue depends on the lick time of the
% trial, the errors of rewardRate and critic do not.
fig = figure('Color', 'w', 'Position', [50, 50, 280 * nM, 280]); tl = tiledlayout(fig, 1, nM, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:nM
    L = rpeModels(k); ax = nexttile(tl); hold(ax, 'on');
    plot(ax, E.lickTime(~rw), E.("rpe_" + L)(~rw), '.', 'Color', grey); plot(ax, E.lickTime(rw), E.("rpe_" + L)(rw), '.', 'Color', green);
    set(ax, 'XScale', 'log'); yline(ax, 0, ':'); xlabel(ax, 'lick time (s)'); title(ax, L); if k == 1, ylabel(ax, 'prediction error'); end
end
exportgraphics(fig, fullfile(outDir, session + "_rpe_by_lick_time.png"), 'Resolution', 150);

% 6c. agreement between the models: Spearman correlation of the prediction errors within rewarded and
% within unrewarded trials. Over all trials every pair correlates strongly, because every error
% contains the reward itself.
vars = ["rpe_" + rpeModels, "rpe_last10"]; X = E{:, vars};
agreeRewarded = array2table(corr(X(rw, :), 'Type', 'Spearman', 'Rows', 'pairwise'), 'VariableNames', vars, 'RowNames', vars);
agreeUnrewarded = array2table(corr(X(~rw, :), 'Type', 'Spearman', 'Rows', 'pairwise'), 'VariableNames', vars, 'RowNames', vars);
disp('Spearman correlation of the prediction errors, rewarded trials'); disp(agreeRewarded);
disp('Spearman correlation of the prediction errors, unrewarded trials'); disp(agreeUnrewarded);

%% 7. Relation to another per-trial signal
% N is a table with one row per trial and the columns session, bpodTrial and signal, for example the
% mean fluorescence or firing rate in a window after the first lick. bpodTrial is the Bpod trial
% number, which equals trialNum for a Bpod session file.
% CHANGE: replace the stand-in below by the recorded signal, for example
%   N = readtable('M01_s01_signal.csv', 'TextType', 'string');
% The stand-in follows reward minus the recent reward rate, with an added dependence on lick time
% and noise, so that the steps below have something to find.
rng(1);
N = table(E.session, E.bpodTrial, E.rpe_last10 + 0.3 * log(E.lickTime) + 0.6 * randn(height(E), 1), 'VariableNames', {'session', 'bpodTrial', 'signal'});

J = innerjoin(E, N, 'Keys', {'session', 'bpodTrial'});
fprintf('%d fitted trials, %d joined with the signal\n', height(E), height(J));

% 7a. Single trials. The signal and the prediction error both contain the reward, so the test is run
% within rewarded and within unrewarded trials. Lick time and trial number are held constant
% (partial Spearman correlation), because both can change the signal on their own. The p value
% compares the correlation with circular shifts of the prediction error along the session.
nShift = 500; rs = RandStream('mt19937ar', 'Seed', 1); C = {};
for L = [rpeModels, "last10"]
    for sub = ["rewarded", "unrewarded"]
        m = (J.rewarded == (sub == "rewarded")) & isfinite(J.("rpe_" + L)) & isfinite(J.signal); n = sum(m);
        if n < 40 || std(J.("rpe_" + L)(m)) == 0, continue; end
        x = J.("rpe_" + L)(m); y = J.signal(m); Z = [log(J.lickTime(m)), J.trialNum(m)];
        r = partialSpearman(x, y, Z); nl = nan(nShift, 1);
        for j = 1:nShift, nl(j) = partialSpearman(circshift(x, randi(rs, [10, n - 10])), y, Z); end
        C{end+1} = table(L, sub, n, r, mean(nl), (1 + sum(abs(nl - mean(nl)) >= abs(r - mean(nl)))) / (1 + nShift), ...
            'VariableNames', {'model', 'trials', 'n', 'rPartial', 'nullMean', 'pShift'}); %#ok<SAGROW>
    end
end
C = vertcat(C{:}); disp(C);
writetable(C, fullfile(outDir, session + "_rpe_signal_correlation.csv"));

% 7b. Binned. Trials are sorted by prediction error into five bins of equal size within rewarded and
% within unrewarded trials, and the mean signal of each bin is plotted against its mean error.
nBin = 5; fig = figure('Color', 'w', 'Position', [50, 50, 280 * nM, 280]); tl = tiledlayout(fig, 1, nM, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:nM
    L = rpeModels(k); ax = nexttile(tl); hold(ax, 'on');
    for sub = [true, false]
        m = J.rewarded == sub; x = J.("rpe_" + L)(m); y = J.signal(m);
        b = min(nBin, ceil(nBin * tiedrank(x) / numel(x)));
        mx = accumarray(b, x, [nBin, 1], @mean); my = accumarray(b, y, [nBin, 1], @mean); se = accumarray(b, y, [nBin, 1], @(v) std(v) / sqrt(numel(v)));
        col = grey; if sub, col = green; end
        errorbar(ax, mx, my, se, 'o-', 'Color', col, 'MarkerFaceColor', col, 'CapSize', 0);
    end
    xlabel(ax, 'prediction error'); title(ax, L); if k == 1, ylabel(ax, 'signal (mean \pm SEM)'); end
end
exportgraphics(fig, fullfile(outDir, session + "_rpe_binned_signal.png"), 'Resolution', 150);

%% 8. Several sessions
% Run steps 1 and 2 once per session file with the same outDir, then collect the saved results:
%
%   files = dir(fullfile(dataRoot, 'M01', 'TimingTask', 'Session Data', '*.mat'));
%   for k = 1:numel(files)
%       ttFitSessionAll(fullfile(files(k).folder, files(k).name), 'models', "rl", 'policyModels', models, ...
%           'policyLabels', labels, 'staticModels', "mix", 'outDir', outDir, 'verbose', false);
%   end
%   C = ttCollectFits(outDir, 'write', true);
%
%   C.trials     one row per trial of all sessions, with rl_<label>_rpe and rl_<label>_value.
%                Join with a signal table on session and bpodTrial as in step 7.
%   C.sessions   one row per session, with the learning rates rl_<label>_alpha_z and the scores
%                rl_<label>_lpd30, rl_<label>_rLog30, sreg_mix_lpd30, sreg_mix_rLog30
%   C.params     one row per parameter and session, with value and SD
%
% Across sessions, compute the correlation of step 7a per session and summarise the per-session
% values per animal. examples/example_join_neural.m shows the alignment check and a hierarchical
% bootstrap over animals and sessions.

function r = partialSpearman(x, y, Z)
% Spearman correlation of x and y after removing the linear effect of the ranks of the columns of Z from the ranks of both
C = [ones(numel(x), 1), tiedrank(Z(:, 1)), tiedrank(Z(:, 2))]; rx = tiedrank(x); ry = tiedrank(y);
ex = rx - C * (C \ rx); ey = ry - C * (C \ ry); r = (ex' * ey) / (norm(ex) * norm(ey));
end
