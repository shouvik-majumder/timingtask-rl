%EXAMPLE_FIT_SESSION  Fit one session with the lick-time distribution, the three policy models and the two dynamic regressions.
%
%   The session is simulated by ttRegSimulate (600 trials, delay 1 s then 2 s) so that the example
%   runs without data. Outputs go to <repo>/output/fit_session: <session>_fits.mat (variable R),
%   <session>_trials.csv (one row per trial) and the figures <session>_<branch>.png.
root = ttSetup(); outDir = fullfile(root, 'output', 'fit_session');

B = ttRegSimulate('nTrials', 600, 'delay', [ones(300, 1); 2 * ones(300, 1)], 'session', "sim_session", 'seed', 4);
R = ttFitSessionAll(B, 'outDir', outDir, 'plot', true);
disp(R.fits(:, {'branch', 'label', 'unit', 'nTrials', 'llPerTrial', 'mae30', 'r30'}));
disp(R.trials(101:105, {'trialNum', 'lickTime', 'delay', 'dist_pEarly', 'rl_threshold_timedMedian', 'rl_threshold_est', 'reg_TR2_mix_pred', 'reg_TR2_mix_bias'}));

% the same fit without the first 50 trials of the session
R50 = ttFitSessionAll(B, 'dropFirst', 50, 'outDir', fullfile(outDir, 'drop50'), 'plot', true);

% a recorded session: a processed file (variable S) or a Bpod file (variable SessionData)
% R = ttFitSessionAll('Z:\Training_data\plots\RD50\RD50_250314_150523.mat', 'outDir', outDir, 'plot', true);
% R = ttFitSessionAll('<animal>_<protocol>_<yyyymmdd>_<HHMMSS>.mat', 'outDir', outDir, 'plot', true);
% T = ttLoadSession(file); R = ttFitSessionAll(T(T.delay < 4, :), 'outDir', outDir);   % a trial table after selection
