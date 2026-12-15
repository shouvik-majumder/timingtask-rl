%EXAMPLE_FIT_SESSION  Fit one session with every model class and read the results.
%
%   Sections: the recorded session shipped with the repository, the result tables, a simulated
%   session with before-cue covariates, the "quick" preset, and scoring with a shuffle control.
%   Outputs go to <repo>/output/fit_session: <session>_fits.mat (variable R), <session>_trials.csv
%   (one row per trial) and the figures <session>_<figure>.png.

%% Setup
% add the repository folders to the path
root = ttSetup();
% folder for the results and figures
outDir = fullfile(root, 'output', 'fit_session');

%% Recorded session, default call
% session file shipped with the repository (variable S, a fixed-delay session)
file = fullfile(root, 'data', 'example_session.mat');
% fit the lick-time distribution, the policy models and the regressions, save the results, draw the figures
results = ttFitSessionAll(file, 'animal', 'M01', 'session', 'M01_s01', 'outDir', outDir, 'plot', true);

%% Result tables
% one row per trial, with the per-trial quantities of every model
trials = results.trials;
% one row per fitted model, with its scores
fits = results.fits;
% one row per fitted quantity, with its value and SD
params = results.params;
% scores: log likelihood per trial of the whole-session fit, and rLog30 and lpd30 on the last 30 %
% of the trials from a second fit on the first 70 % (heldOut true)
disp(fits(fits.unit == "session", {'branch', 'label', 'nTrials', 'llPerTrial', 'rLog30', 'lpd30', 'heldOut'}));
% three per-trial model quantities next to the lick time (s)
disp(trials(101:105, {'trialNum', 'lickTime', 'rl_threshold_timedMedian', 'sreg_mix_pred', 'reg_TR2_mix_bias'}));
% one parameter with its SD: coefficient of the previous log lick time in the static regression
isCoefficient = params.branch == "sreg" & params.label == "mix" & params.param == "coef_T1";
disp(params(isCoefficient, {'branch', 'label', 'param', 'value', 'sd'}));

%% Simulated session with before-cue covariates
% two covariates with an effect on the lick time
covariates = ["preCue_stopLickTimer", "preCue_nLicks"];
% required delay of every trial: 1 s for 300 trials, then 2 s
delay = [ones(300, 1); 2 * ones(300, 1)];
% simulate 600 trials with generating coefficients 0.25 and -0.20 (log s per log unit)
simulated = ttRegSimulate('nTrials', 600, 'delay', delay, 'session', "sim_session", 'seed', 4, 'covariates', covariates, 'coefCov', [0.25 -0.20]);
% fit, with the two columns as covariates of the regressions and of the policy model
resultsCov = ttFitSessionAll(simulated, 'covariates', covariates, 'policyCovariates', covariates, 'outDir', outDir, 'plot', true);
% fitted covariate coefficients of the three model classes with their SD
isCovariate = ismember(resultsCov.params.param, ["coef_stopLickTimer", "coef_nLicks", "b_stopLickTimer", "b_nLicks"]);
disp(resultsCov.params(isCovariate, {'branch', 'label', 'param', 'value', 'sd'}));

%% Quick preset
% one policy model, one static regression and one dynamic regression
resultsQuick = ttFitSessionAll(simulated, 'models', "quick", 'outDir', fullfile(outDir, 'quick'));
disp(resultsQuick.fits(resultsQuick.fits.unit == "session", {'branch', 'label', 'llPerTrial', 'rLog30', 'lpd30'}));

%% Scoring with a shuffle control
% the regressions fitted to the session and to a shuffled copy of it (trial order and covariate rows
% permuted), each fitted on its first 70 % and scored on its last 30 %
resultsShuffle = ttFitSessionAll(simulated, 'models', "regression", 'covariates', covariates, 'scoring', "both", 'shuffle', "all", 'outDir', fullfile(outDir, 'shuffle_control'), 'plot', true);
% scores of the session next to the scores of the shuffled copy (suffix _sh)
% (a permutation of the trials also removes slow drift within the session, so lpd30_sh can exceed lpd30)
isSession = resultsShuffle.fits.unit == "session";
disp(resultsShuffle.fits(isSession, {'branch', 'label', 'rLog30', 'rLog30_sh', 'lpd30', 'lpd30_sh', 'nShuffle'}));

%% Other inputs and options
% a Bpod session file (variable SessionData, with before-cue covariates)
% results = ttFitSessionAll('<animal>_<protocol>_<yyyymmdd>_<HHMMSS>.mat', 'outDir', outDir, 'plot', true);
% a trial table after a selection of trials
% trialTable = ttLoadSession(file);
% results = ttFitSessionAll(trialTable(trialTable.delay < 4, :), 'outDir', outDir);
% the same fit without the first 50 trials of the session
% results = ttFitSessionAll(file, 'dropFirst', 50, 'outDir', outDir);
