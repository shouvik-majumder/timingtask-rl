%EXAMPLE_FIT_ANIMAL  Fit every session of one animal and read the summary across sessions.
%
%   The animal is simulated (two fixed-delay sessions at 1.8 s, then two sessions switching between
%   1 s and 3 s, 400 trials each, with before-cue covariates). Policy models take an empirical-Bayes
%   prior over the sessions of the animal, the static regressions a prior centred on the pooled fit
%   of the phase, and the settings of the dynamic regressions are fitted crossfold within a phase.
%   Outputs go to <repo>/output/fit_animal: <session>_fits.mat and <session>_trials.csv per session,
%   SIM01_summary.csv, SIM01_summary.mat and the figures of the sessions and of the animal. A
%   parallel pool, when open, runs the sessions of the policy fits in parallel.

%% Setup
% add the repository folders to the path
root = ttSetup();
% folder for the results and figures
outDir = fullfile(root, 'output', 'fit_animal');

%% Simulated animal
% sessions of the animal: 2 fixed-delay sessions, 2 switching sessions, 400 trials each
schedule = struct('cue', 0, 'delay', 0, 'fixed', 2, 'switching', 2, 'target', 1.8, 'switchDelays', [1.0 3.0], 'trialsPerSession', 400);
% dataset with one animal (SIM01) and before-cue covariates
dataset = ttSimulateDataset('nAnimals', 1, 'seed', 3, 'schedule', schedule, 'covariates', true);

%% Fit of all sessions
% every model on every session, 4 empirical-Bayes iterations for the policy models
results = ttFitAnimalAll(dataset, 'SIM01', 'outDir', outDir, 'plot', true, 'ebIter', 4);

%% Results
% one row per session with every fitted quantity and score as a column
summary = results.summary;
disp(summary(:, {'session', 'phase', 'nFitted', 'dist_weightEarly', 'rl_threshold_lpd30', 'rl_thresholdPreCue_lpd30', 'reg_TR2_mix_lpd30', 'reg_TR2_mix_settingsMode'}));
% covariate coefficients of the policy model per session with their SD
params = results.params;
isCovariate = params.label == "thresholdPreCue" & ismember(params.param, ["b_stopLickTimer", "b_nLicks"]);
disp(params(isCovariate, {'session', 'param', 'value', 'sd'}));
% generating values of the two coefficients
disp(dataset.truth(:, {'animal', 'b_stopLickTimer', 'b_nLicks'}));

%% Other inputs and options
% scores of shuffled copies next to the scores of the sessions
% results = ttFitAnimalAll(dataset, 'SIM01', 'outDir', outDir, 'scoring', "both", 'shuffle', "all");
% recorded sessions: Bpod files in <dataRoot>/<animal>/<protocol>/Session Data
% results = ttFitAnimalAll(dataRoot, 'M01', 'outDir', outDir, 'buildOptions', {'pattern', fullfile('*', 'Session Data', '*.mat')});
% recorded sessions: processed files (variable S) in <dataRoot>/<animal>
% results = ttFitAnimalAll(dataRoot, 'M01', 'outDir', outDir, 'plot', true);
