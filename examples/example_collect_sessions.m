%EXAMPLE_COLLECT_SESSIONS  Fit several session files one by one, collect the results and use them.
%
%   Four simulated sessions are saved as trial tables, each file is fitted by ttFitSessionAll, and
%   ttCollectFits gathers the saved results into tables over all sessions. Outputs go to
%   <repo>/output/collect: data/<session>.mat (the trial tables), fits/<session>_fits.mat and
%   <session>_trials.csv (one fit per session), and fits/sessions.csv, trials.csv, fits.csv,
%   params.csv (all sessions).

%% Setup
% add the repository folders to the path
root = ttSetup();
% folder of the session files and folder of the fits
dataDir = fullfile(root, 'output', 'collect', 'data');
fitDir = fullfile(root, 'output', 'collect', 'fits');
if ~exist(dataDir, 'dir')
    mkdir(dataDir);
end

%% Four simulated sessions saved as trial tables
for k = 1:4
    % simulate 400 trials with a required delay of 1.5 s
    name = "SIM01_s0" + k;
    simulated = ttRegSimulate('nTrials', 400, 'delay', 1.5, 'session', name, 'seed', k);
    % trial table with the columns a fit needs: lick time (s), reward (true or false), delay (s)
    trials = table(simulated.trialNum, simulated.tau, simulated.R == 1, simulated.delay, 'VariableNames', {'trialNum', 'lickTime', 'rewarded', 'delay'});
    % one file per session, named after the session
    save(fullfile(dataDir, name + ".mat"), 'trials');
end

%% One fit per session file
% every session file of the data folder
files = dir(fullfile(dataDir, '*.mat'));
for k = 1:numel(files)
    file = fullfile(files(k).folder, files(k).name);
    % fit the session with the "quick" preset and save the result to the fit folder
    ttFitSessionAll(file, 'animal', "SIM01", 'models', "quick", 'outDir', fitDir, 'verbose', false);
end

%% Collected tables
% read every <session>_fits.mat of the fit folder and write the tables as csv files
collected = ttCollectFits(fitDir, 'write', true);
% one row per session, one row per trial, one row per fitted quantity
sessions = collected.sessions;
trials = collected.trials;
params = collected.params;
% fitted quantities and scores of every session, one column each
disp(sessions(:, {'session', 'animal', 'nFitted', 'sreg_mix_coef_T1', 'reg_TR2_mix_rLog30', 'reg_TR2_mix_lpd30'}));

%% Downstream use: one parameter per session with its SD
% coefficient of the previous log lick time in the static regression
isCoefficient = params.branch == "sreg" & params.label == "mix" & params.param == "coef_T1";
coefficient = params(isCoefficient, {'session', 'param', 'value', 'sd'});
disp(coefficient);

%% Downstream use: join with another per-trial table
% another table with one row per trial and the keys session and trialNum (random numbers stand in
% for a measurement such as a neural signal)
signal = randn(height(trials), 1);
other = table(trials.session, trials.trialNum, signal, 'VariableNames', {'session', 'trialNum', 'signal'});
% per-trial model quantities: the slowly varying bias of the dynamic regression (s) and the
% predicted median of the static regression (s)
modelColumns = trials(:, {'session', 'trialNum', 'lickTime', 'reg_TR2_mix_bias', 'sreg_mix_pred'});
% rows matched on session and trial number
joined = innerjoin(modelColumns, other, 'Keys', {'session', 'trialNum'});
disp(joined(101:105, :));
