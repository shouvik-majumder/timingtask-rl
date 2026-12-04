%EXAMPLE_FIT_ANIMAL  Fit every session of one animal: distribution per session, policy models with an empirical-Bayes prior, regressions grouped by phase.
%
%   The animal is simulated by ttSimulateDataset (two fixed-delay sessions at 1.8 s, then two
%   switching sessions between 1 s and 3 s, 400 trials each) so that the example runs without data.
%   The regression settings are fitted crossfold within each phase. Outputs go to
%   <repo>/output/fit_animal: one <session>_fits.mat and <session>_trials.csv per session,
%   SIM01_summary.csv and SIM01_summary.mat, and the figures of every session. A parallel pool, when
%   open, runs the sessions of the policy fits in parallel.
root = ttSetup(); outDir = fullfile(root, 'output', 'fit_animal');

sched = struct('cue', 0, 'delay', 0, 'fixed', 2, 'switching', 2, 'target', 1.8, 'switchDelays', [1.0 3.0], 'trialsPerSession', 400);
D = ttSimulateDataset('nAnimals', 1, 'seed', 3, 'schedule', sched);
R = ttFitAnimalAll(D, 'SIM01', 'outDir', outDir, 'plot', true);
disp(R.summary(:, {'session', 'phase', 'nFitted', 'dist_weightEarly', 'rl_threshold_llPerTrial', 'reg_TR2_mix_ll30', 'reg_TR2_mix_settingsMode'}));

% recorded sessions: one folder per animal of processed files (variable S) ...
% R = ttFitAnimalAll('Z:\Training_data\plots', 'RD50', 'outDir', outDir, 'plot', true);
% ... or of Bpod files in <root>/<animal>/<protocol>/Session Data
% R = ttFitAnimalAll('Z:\Training_data', 'RD50', 'outDir', outDir, 'buildOptions', {'pattern', fullfile('*', 'Session Data', '*.mat')});
% ... or a dataset built beforehand
% D = ttBuildDataset('Z:\Training_data\plots', "RD50"); R = ttFitAnimalAll(D, 'RD50', 'outDir', outDir, 'dropFirst', 50);
