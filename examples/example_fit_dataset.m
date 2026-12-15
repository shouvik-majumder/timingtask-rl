%EXAMPLE_FIT_DATASET  Fit every animal of a cohort and compare a fitted parameter between two groups.
%
%   The cohort is simulated: six animals in two groups (A and B, group B learns at half the rate),
%   each with three delay-training sessions and one fixed-delay session of 300 trials. Group labels
%   are copied to the output tables and enter no fit. Outputs go to <repo>/output/fit_dataset:
%   sessions.csv (one row per session), trials.csv, fits.csv, params.csv, dataset_fits.mat, one
%   folder per animal and group_alpha_up.csv. A second run reads the finished animals from their
%   folders. A parallel pool, when open, runs the animals in parallel.

%% Setup
% add the repository folders to the path
root = ttSetup();
% folder for the results
outDir = fullfile(root, 'output', 'fit_dataset');

%% Simulated cohort
% sessions of every animal: 3 delay-training sessions and 1 fixed-delay session, 300 trials each
schedule = struct('cue', 0, 'delay', 3, 'fixed', 1, 'switching', 0, 'target', 1.8, 'switchDelays', [1.0 3.0], 'trialsPerSession', 300);
% dataset of six animals in two groups
dataset = ttSimulateDataset('nAnimals', 6, 'seed', 6, 'schedule', schedule);
disp(dataset.sessions(1:4, {'animal', 'session', 'stage', 'phase', 'group'}));

%% Fit of all animals
% the policy model that tracks a threshold from the outcomes
threshold = {'family', 'lnexp', 'timed', 'historyLearn', 'early', 'fixed', 'rule', 'threshold'};
% every animal with this policy model, the static regression mix and the dynamic regression TR2_mix
results = ttFitDatasetAll(dataset, outDir, 'models', "quick", 'policyModels', {threshold}, 'policyLabels', "threshold", 'ebIter', 4);

%% Results
% one row per session with group, phase and every fitted quantity and score as a column
sessions = results.sessions;
disp(sessions(1:4, {'animal', 'session', 'phase', 'group', 'rl_threshold_alpha_up', 'sreg_mix_coef_T1', 'reg_TR2_mix_coef_bias', 'reg_TR2_mix_lpd30'}));
fprintf('%d sessions, %d trials, %d animals without a fit\n', height(sessions), height(results.trials), height(results.failed));

%% Group comparison of the learning rate
% difference between the groups per stage, the animal as the unit (hierarchical bootstrap, permutation test)
comparison = ttGroupCompare(sessions, 'rl_threshold_alpha_up', 'A', 'B', 'by', 'stage', 'nBoot', 1000, 'nPerm', 1000);
disp(comparison);
writetable(comparison, fullfile(outDir, 'group_alpha_up.csv'));
% generating learning rates of the animals
disp(dataset.truth(:, {'animal', 'group', 'alpha_up'}));

%% Recorded sessions
% a table that assigns every animal to a group
% groups = table(["M01"; "M02"; "M03"; "M04"], ["A"; "A"; "B"; "B"], 'VariableNames', {'animal', 'group'});
% dataset of the Bpod files in <dataRoot>/<animal>/<protocol>/Session Data
% dataset = ttBuildDataset(dataRoot, groups.animal, 'groups', groups, 'pattern', fullfile('*', 'Session Data', '*.mat'));
% results = ttFitDatasetAll(dataset, outDir);
