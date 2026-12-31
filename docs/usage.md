# Usage

In the self-timed licking task a head-fixed mouse hears a cue and licks, and the first lick after
the cue is rewarded when it comes at or after a required delay. `ttFitSessionAll` fits one session
of the task with every model family and returns one table row per trial. `ttCollectFits` collects
the results of several sessions into common tables. Further functions fit all sessions of one
animal together, a dataset of several animals, and hierarchical regressions over a cohort
([Fits across sessions and animals](#fits-across-sessions-and-animals)). The models are defined in
[models.md](models.md) and the output columns in [outputs.md](outputs.md).

## Requirements and installation

MATLAB R2022a or later with the Optimization Toolbox and the Statistics and Machine Learning
Toolbox. The Parallel Computing Toolbox is used when a parallel pool is open. No function starts a
pool.

```
git clone https://github.com/shouvik-majumder/timingtask-rl.git
```

```matlab
cd timingtask-rl
repo = ttSetup();        % adds the folders of src to the path and returns the repository folder
```

`ttSetup` is run once per MATLAB session, from the repository folder or with the repository folder
on the path. The tests are run with `addpath tests`, then `run_tests` (session models and
wrappers) and `test_hier` (hierarchical regressions).

## Input data

A session is read from a Bpod session file, from a processed session file, from a trial table, or
from a session structure. `ttFitSessionAll` accepts each of them as its first argument.

| input | form | before-cue covariates |
|---|---|---|
| Bpod session file | `.mat` file with the variable `SessionData`, named `<animal>_<protocol>_<yyyymmdd>_<HHMMSS>.mat` | all ten, computed from the recorded states and lick events |
| processed session file | `.mat` file with the variable `S`, named `<animal>_<yymmdd>_<HHMMSS>.mat` | `preCue_stopLickPeriod` and `preCue_nLicks`, when the fields `S.Trial.StopLickPeriod` and `S.Trial.numLickbefore0` are present |
| trial table | MATLAB table, or a `.csv` or `.mat` file that holds one, with the columns `lickTime` (s) and `rewarded` (true or false) or `outcome`, and optionally `delay` (s), `trialNum`, `session`, and `animal` | the `preCue_<name>` columns of the table |
| session structure | structure with the fields `tau` (lick time, s) and `R` (reward, 0 or 1), and optionally `delay`, `trialNum`, `session`, `cov`, `covNames` | the columns of `cov` |

A **before-cue covariate** is a measurement of a trial that is complete when the cue starts, such
as the number of licks before the cue. The ten covariates are defined in
[models.md](models.md#before-cue-covariates). The models with covariates are fitted when the input
provides the covariates and are left out otherwise.

`ttLoadSession` returns the trial table of a session file, with one row per trial.

```matlab
root   = 'D:\data';                      % folder with one subfolder per animal
outDir = 'D:\fits';                      % folder for the results
file   = fullfile(root, 'M01', 'TimingTask', 'Session Data', 'M01_TimingTask_20250221_155134.mat');
```

```matlab
T = ttLoadSession(file);
```

| column | meaning | unit |
|---|---|---|
| `animal`, `session` | names. The session name is `<animal>_<yymmdd>_<HHMMSS>` | |
| `trialNum` | position of the trial in the file: the Bpod trial number for a Bpod file | |
| `bpodTrial` | Bpod trial number | |
| `lickTime` | time from the cue to the first lick of the trial, `NaN` without a lick | s |
| `outcome` | 0 early lick (first lick before the required delay), 1 reward, 2 no response, 3 no-cue trial | |
| `rewarded` | `outcome` equal to 1 | |
| `delay` | required delay: the time after the cue before which a lick earns no reward | s |
| `cued` | cued trial: outcome 0 or 1, a first lick after the cue, and a defined required delay | |
| `noCue` | `outcome` equal to 3 | |
| `preCue_<name>` | the ten before-cue covariates | s, count, or 1/s |

In a Bpod file the cue is the start of the state `SamplePeriod`, the first lick is the first
`Port1In` event after it, the outcome comes from the states `Reward`, `NoResponse`, `EarlyLick`,
`EarlyLickSample`, and `NoSoundTrial`, and the required delay is `TrialSettings.currentDelay`
(`GUI.DelayPeriod` when the field is absent). From a processed file the fields
`S.Trial.firstLickTime`, `S.Trial.ResponseTypeVector`, and `S.TrialSetting.DelayPeriod` are read.

The models are fitted to the **fitted trials** of the session: the cued trials that remain after the
option `'dropFirst'` has removed trials from the start of the session. No model of the default lists
takes the required delay of a trial as an input.

## One session

`ttFitSessionAll` fits one session with four model families and returns the result structure `R`.

| family | model |
|---|---|
| lick-time distribution | every lick time of the session is a draw from one distribution: a mixture of a **timed component** (licks timed relative to the cue, a log-normal distribution) and an **early component** (licks emitted soon after the cue at a constant rate, an exponential distribution) |
| policy models | reinforcement-learning models. The **policy** is the distribution of the lick time on a trial, and the lick time that the animal aims for changes from trial to trial by a learning rule |
| static regressions | regression of log lick time on the lick times and outcomes of the previous trials, with coefficients that are constant within the session |
| dynamic regressions | the same regression with a **bias** (the intercept, the typical log lick time) that drifts from trial to trial. A Kalman filter, an algorithm that updates an estimate after every trial, follows the bias |

```matlab
R = ttFitSessionAll(file, 'outDir', outDir, 'plot', true);
```

| field | content |
|---|---|
| `R.trials` | one row per trial of the session: the behaviour and the per-trial quantities of every model |
| `R.fits` | one row per model: log-likelihood and scores |
| `R.params` | one row per fitted quantity: value and SD (standard deviation) |
| `R.density` | the fitted density of the lick time of every model on a grid of lick times |
| `R.dist`, `R.rl`, `R.sreg`, `R.reg` | details of the lick-time distribution, the policy models, the static regressions, and the dynamic regressions |
| `R.settings` | options of the call, trial counts, and run time |

With `'outDir'` the call writes `<session>_fits.mat` (variable `R`) and `<session>_trials.csv`
(`R.trials`), and with `'plot', true` the figures `<session>_<figure>.png`.

### Models

The option `'models'` selects a preset, a named list of models. A list of presets gives their
union. The lick-time distribution is fitted with every preset.

| preset | policy models | static regressions | dynamic regressions |
|---|---|---|---|
| `"all"` (default) | `static`, `policyGradient`, `threshold`, `thresholdPreCue` | `t`, `mix`, `t_cov`, `mix_cov` | `TR2_mix`, `TR2_mix_cov`, `TR2_log_t` |
| `"quick"` | `static` | `mix` | `TR2_mix` |
| `"rl"` | the policy models of `"all"` | none | none |
| `"regression"` | none | the static regressions of `"all"` | the dynamic regressions of `"all"` |
| `"dist"` | none | none | none |

The names in the table are the labels of the models. A label appears in the column names of the
outputs, for example `rl_threshold_timedMedian` and `reg_TR2_mix_bias`.

| label | model |
|---|---|
| `static` | policy that is the same on every trial |
| `policyGradient` | policy-gradient actor: the lick time aimed for moves towards rewarded lick times and away from unrewarded ones |
| `threshold` | threshold-tracking actor: the animal keeps an estimate of the required delay and corrects it when an outcome contradicts it |
| `thresholdPreCue` | `threshold` with terms of the before-cue covariates |
| `t`, `mix` | static regression of log lick time on the two previous lick times and outcomes, with Student-t noise (`t`) or with a timed and an early component (`mix`) |
| `t_cov`, `mix_cov` | the same with the before-cue covariates |
| `TR2_mix`, `TR2_log_t` | dynamic regression: the same regressors with a bias that drifts within the session, with a timed and an early component (`TR2_mix`) or Student-t noise (`TR2_log_t`) |
| `TR2_mix_cov` | `TR2_mix` with the before-cue covariates |

The options `'policyModels'`, `'staticModels'`, and `'regModels'` replace the lists of the preset.

```matlab
Rquick = ttFitSessionAll(file, 'models', "quick");                    % one model per family
Rreg = ttFitSessionAll(file, 'models', ["dist", "regression"]);     % union of two presets
twoRates = {'family', 'lnexp', 'timed', 'historyLearn', 'early', 'fixed', 'rule', 'threshold', 'tieRates', false};
Rcustom = ttFitSessionAll(file, 'policyModels', {twoRates}, 'policyLabels', "twoRates", 'staticModels', "mix", 'regModels', "TR2_mix");
```

A policy model is given as a list of `ttModel` arguments. `'tieRates', false` gives the
threshold-tracking actor separate learning rates for upward and downward moves of its estimate.

### Options

| option | meaning | default |
|---|---|---|
| `'models'` | preset or list of presets | `"all"` |
| `'policyModels'`, `'policyLabels'` | policy models as `ttModel` argument lists, and their labels | those of the preset |
| `'staticModels'` | static regressions: `"t"`, `"mix"`, `"t_cov"`, `"mix_cov"` | those of the preset |
| `'regModels'` | dynamic regressions: `ttRegModel` names or specifications | those of the preset |
| `'covariates'` | before-cue covariates of the regressions with covariates | `"preCue"` (nine columns) |
| `'policyCovariates'` | before-cue covariates of `thresholdPreCue` | `"preCue7"` (seven columns) |
| `'dropFirst'` | number of trials removed from the start of the session before the fit | 0 |
| `'distFamily'` | family of the lick-time distribution | `'ln_exp'` |
| `'minBlock'` | fewest trials of a delay block (the trials of a session that share one required delay) that is fitted on its own | 80 |
| `'nStarts'` | starting points of the fit of each policy model | 3 |
| `'scoring'`, `'shuffle'`, `'nShuffle'`, `'shuffleSeed'` | scoring mode and shuffle control | `"split"`, `"all"`, 1, 1 |
| `'animal'`, `'session'` | names written to the tables | from the input |
| `'outDir'` | output folder | none |
| `'plot'` | figures of `ttPlotSessionFit` | false |
| `'verbose'` | progress lines | true |

A session needs at least 30 fitted trials. A before-cue covariate is available when it has at
least 10 finite values on the fitted trials that are not all equal. A model with covariates uses
the available covariates of its list. When none is available the model is left out with a message,
and its name is recorded in `R.settings.skipped`.

### Scores

`R.fits` holds three scores of every model. The log density (`lpd30`) is the logarithm of the
density that the model assigns to the observed lick time, averaged over the scored trials. The
within-session correlation (`rLog30`) is the correlation over the scored trials between the log of
the lick time that the model predicts and the log of the observed lick time. The median absolute
error (`mae30`) is the median absolute difference between predicted and observed lick time (s).
The option `'scoring'` sets the trials on which the scores are computed.

| `'scoring'` | fits | scores |
|---|---|---|
| `"split"` (default) | every model is fitted a second time on the first 70 % of the fitted trials | `lpd30`, `rLog30`, `r30`, `mae30` on the last 30 %, which are held-out trials: they did not enter the fit that predicts them |
| `"shuffle"` | every model is also fitted to shuffled copies of the session, in which the trials are in random order | `lpdAll`, `rLogAll`, `maeAll` on all fitted trials for the session, and the same scores of the copies in the columns with the suffix `_sh` |
| `"both"` | the fits of `"split"` for the session and for shuffled copies | the scores of `"split"`, and the same scores of the copies with the suffix `_sh` |
| `"none"` | no further fit | `lpd30`, `rLog30`, `r30`, `mae30` on the last 30 % of the trials, which entered the fit |

The per-trial columns of `R.trials` and the parameters of `R.params` come from the fit to all
fitted trials in every mode.

```matlab
Rboth = ttFitSessionAll(file, 'models', "quick", 'scoring', "both", 'nShuffle', 2);
Rboth.fits(Rboth.fits.unit == "session", {'label', 'lpd30', 'lpd30_sh', 'rLog30', 'rLog30_sh', 'heldOut'})
```

The difference between the score of the session and the score of the shuffled copies is the part
of the score that depends on the trial order and on the before-cue covariates. A permutation
of the trial order also removes slow drift of the lick time within the session, so the log density
of a shuffled copy can exceed that of the session for a model without a drifting term. The
within-session correlation is the score to compare with the shuffle control. The option `'shuffle'`
selects the relation that the copies remove: `"all"` (trial order and before-cue covariates,
default), `"order"`, or `"covariates"`.

### Run time

Run times on simulated sessions, on one processor core:

| call | session | time |
|---|---|---|
| default (preset `"all"`, scoring `"split"`) | 250 trials | 50 s |
| default | 400 trials | 60 s |
| `'models', "quick"` | 250 trials | 5 s |
| `'models', "quick", 'scoring', "both", 'nShuffle', 2` | 250 trials | 7 s |
| `'models', "quick", 'scoring', "none", 'nStarts', 1` | 400 trials | 2 s |

The policy models take most of the time of the default call. Each shuffled copy adds one more fit
of every model.

### Figures

`'plot', true` saves six figures per session. `ttPlotSessionFit(R)` draws them from a result
structure.

| figure | content |
|---|---|
| `overview` | lick times by trial with the required delay, one panel per model family. Lines show, per model, the median of the timed component (policy models), the predicted lick time (static regressions) or the bias as a lick time (dynamic regressions). A vertical dotted line marks the first scored trial of the scoring mode `"split"` |
| `density` | per model: histogram of the lick times with the fitted density |
| `prediction` | per model: observed against predicted lick time on the scored trials. Dots are trials, and the thick line is the median observed lick time in tenths of the predicted lick time |
| `scores` | log density and within-session correlation of every model. Open circles show the shuffled copies when the fit has them |
| `pit` | per model: histogram of the fitted distribution function at the observed lick times. A model whose distribution matches the data gives a flat histogram |
| `coef` | coefficients of the trial history and of the before-cue covariates of every model, with ± 1.96 SD |

### Results

`R.fits`, `R.trials`, and `R.params` are MATLAB tables, read by row selection and column name.

```matlab
R.fits(:, {'branch', 'label', 'nParam', 'llPerTrial', 'lpd30', 'rLog30', 'mae30'})   % one row per model
t = R.trials;                                                 % one row per trial
x = t.reg_TR2_mix_biasLog(t.fitted);                          % a per-trial column on the fitted trials
p = R.params(R.params.label == "threshold" & R.params.param == "alpha_up", {'param', 'value', 'sd'})
```

A per-trial column is named `<prefix>_<label>_<quantity>`, with the prefix `dist` (lick-time
distribution), `rl` (policy models), `sreg` (static regressions), or `reg` (dynamic regressions).
Trials that are not fitted have `NaN` in the model columns. In `R.fits`, `llPerTrial` is the
log-likelihood per trial of the fit to all fitted trials, and `lpd30`, `rLog30`, and `mae30` are the
scores of the preceding section. `R.params` lists every parameter with
its value and its SD. The SD of a policy parameter is a posterior SD: an interval of ± 1.96 SD
around the value is an approximate 95 % interval.

| quantity | column |
|---|---|
| probability that the lick came from the early component | `dist_pEarly`, `rl_<label>_resp`, `reg_<label>_qExp` |
| median of the timed component before the trial: the lick time that the policy aims for | `rl_<label>_timedMedian` (s) |
| estimate of the required delay before the trial | `rl_threshold_est` (log s) |
| reward prediction error of the trial and expected reward before the outcome | `rl_<label>_rpe`, `rl_<label>_value` |
| bias before the trial, from the earlier trials | `reg_<label>_biasLog` (log s), `reg_<label>_bias` (s) |
| bias given all trials of the session | `reg_<label>_biasSmoothLog` (log s) |
| predicted lick time | `rl_<label>_predMedian`, `sreg_<label>_pred`, `reg_<label>_pred` (s) |

## Several sessions

Each session is fitted by its own call of `ttFitSessionAll`. `ttCollectFits` reads the saved
results of a folder and stacks them into one set of tables.

```matlab
files = dir(fullfile(root, 'M01', 'TimingTask', 'Session Data', '*.mat'));
fitDir = fullfile(outDir, 'sessions');
for k = 1:numel(files)
    ttFitSessionAll(fullfile(files(k).folder, files(k).name), 'models', "quick", 'outDir', fitDir, 'verbose', false);
end
C = ttCollectFits(fitDir, 'write', true);
```

| field | content |
|---|---|
| `C.sessions` | one row per session, with one column per parameter and score: `<branch>_<label>_<param>` and `<branch>_<label>_<score>` |
| `C.trials` | `R.trials` of all sessions, one row per trial, keyed by `session` and `trialNum` |
| `C.fits` | `R.fits` of all sessions |
| `C.params` | `R.params` of all sessions, with value and SD |
| `C.files`, `C.skipped` | files read, and files without a session result |

`'write', true` saves the four tables as `sessions.csv`, `trials.csv`, `fits.csv`, and `params.csv`
in the folder. A column that is absent from a session, such as a model that was not fitted, is
`NaN` there. `ttCollectFits` also accepts a cell array of result structures.

A parameter across sessions is one column of `C.sessions`, or a selection of `C.params` when the
SD is needed.

```matlab
C.sessions(:, {'session', 'nFitted', 'sreg_mix_coef_R1', 'reg_TR2_mix_lpd30'})
C.params(C.params.label == "mix" & C.params.param == "coef_R1", {'session', 'value', 'sd'})
S = readtable(fullfile(fitDir, 'sessions.csv'), 'TextType', 'string');      % the saved per-session table
```

The per-trial table joins with another per-trial table of the same sessions on `session` and
`trialNum`, or on `session` and `bpodTrial` when the other table counts trials by the Bpod trial
number. `N` stands for a table of a per-trial neural measure with the columns `session`,
`bpodTrial`, and `dff`.

```matlab
N = table(C.trials.session, C.trials.bpodTrial, randn(height(C.trials), 1), 'VariableNames', {'session', 'bpodTrial', 'dff'});   % stand-in values
J = innerjoin(C.trials, N, 'Keys', {'session', 'bpodTrial'});
```

The check of the trial alignment and the information that each model quantity uses about its own
trial are described in [neural-data.md](neural-data.md).

## Prediction errors on single trials

A reward prediction error is the reward of a trial minus the reward that the model expected before
the outcome. Three policy models compute one on every trial, and they differ in the expected
reward.

| label in this section | model | expected reward |
|---|---|---|
| `rewardRate` | policy-gradient actor | running average of the earlier rewards |
| `critic` | actor with a critic | value learned by a critic with its own learning rate |
| `stepValue` | step-shaped action value | value of the lick time of the trial, which rises from 0 to 1 around the estimated required delay |

```matlab
base   = {'family', 'lnexp', 'timed', 'historyLearn', 'early', 'fixed'};
models = {[base, {'signal', 'rate', 'rule', 'pg'}], [base, {'signal', 'td', 'rule', 'pg'}], [base, {'rule', 'stepq'}]};
labels = ["rewardRate", "critic", "stepValue"];
Rp = ttFitSessionAll(file, 'models', "rl", 'policyModels', models, 'policyLabels', labels, 'staticModels', "mix", 'outDir', fullfile(outDir, 'rpe'));
```

`'models', "rl"` fits the policy models and the lick-time distribution, `'policyModels'` replaces
the policy models of the preset by the three models, and `'staticModels', "mix"` adds the static
regression as the reference.

```matlab
Rp.fits(Rp.fits.unit == "session", {'branch', 'label', 'nParam', 'lpd30', 'rLog30'})
Rp.params(Rp.params.branch == "rl" & startsWith(Rp.params.param, "alpha"), {'label', 'param', 'value', 'sd'})
E = Rp.trials(Rp.trials.fitted, {'session', 'bpodTrial', 'trialNum', 'lickTime', 'rewarded', 'rl_rewardRate_rpe', 'rl_rewardRate_value', 'rl_stepValue_rpe', 'rl_stepValue_value'});
```

The first line lists the held-out scores of each model next to the static regression (`sreg`,
`mix`). The second line lists the learning rates with their SD: `alpha_z` scales the move of the
timed lick time after one trial, and `alpha_v` is the learning rate of the critic. A learning rate
of 0 with SD `NaN` is at its lower bound, which means that the timed lick time does not follow the
error in that session. The third line takes the per-trial errors and expected rewards.

| column | content | information used |
|---|---|---|
| `rl_<label>_rpe` | reward prediction error of the trial | outcome of the trial |
| `rl_<label>_value` | expected reward before the outcome | earlier trials (`rewardRate`, `critic`), and the lick time of the trial (`stepValue`) |

The error and most recorded signals both follow the reward itself. The relation of a signal to the
error is therefore computed within rewarded and within unrewarded trials, with the lick time and
the trial number held constant. `N` stands for a per-trial table of the signal with the columns
`session`, `bpodTrial`, and `signal`.

```matlab
N = table(E.session, E.bpodTrial, randn(height(E), 1), 'VariableNames', {'session', 'bpodTrial', 'signal'});   % stand-in values
J = innerjoin(E, N, 'Keys', {'session', 'bpodTrial'});
m = J.rewarded;                                                                 % rewarded trials
r = partialcorr(J.rl_rewardRate_rpe(m), J.signal(m), [log(J.lickTime(m)), J.trialNum(m)], 'Type', 'Spearman')
```

`examples/example_rpe_session.m` contains these steps for one session with comments: the fit, the
comparison with the static regression, the learning rates, a CSV file of the per-trial errors,
figures of the errors by trial and by lick time, the correlation with a signal against a
circular-shift null, and the mean signal in five bins of the error. The lines to change for a new
session are marked `CHANGE`. For several sessions the fit runs once per session file with one
output folder, and `ttCollectFits` stacks the results: `C.trials` holds the errors of all
sessions, and `C.sessions` the learning rates in the columns `rl_<label>_alpha_z`.

## Worked examples

Each block runs after the installation block, which defines `repo`. The blocks use the recorded
session in `data/example_session.mat` or simulated sessions. The scripts in `examples` contain the
same steps with comments.

### One session with the default models

The block fits the recorded example session and prints one row per
model with its scores on the held-out trials. The session is a processed file without before-cue
covariates, so the four models with covariates are left out. The call takes about one minute.

```matlab
example = fullfile(repo, 'data', 'example_session.mat');
R = ttFitSessionAll(example, 'animal', 'M01', 'session', 'M01_s01');
disp(R.fits(R.fits.unit == "session", {'branch', 'label', 'llPerTrial', 'lpd30', 'rLog30', 'mae30'}))
```

### A reduced model set

The block fits one model per family with one starting point and
without the second fit of the scoring, and prints the run time.

```matlab
Rq = ttFitSessionAll(example, 'models', "quick", 'scoring', "none", 'nStarts', 1, 'verbose', false);
fprintf('%.0f s\n', Rq.settings.runtime_s)
```

### A session with two delay blocks

The block simulates a session with a required delay of 1 s for
200 trials and 2 s for 200 trials, and prints the lick-time distribution of the session and of
each delay block, and the number of trials per delay block.

```matlab
B = ttRegSimulate('nTrials', 400, 'delay', [ones(200, 1); 2 * ones(200, 1)], 'covariates', "preCue", 'seed', 2);
R2 = ttFitSessionAll(B, 'models', "quick", 'verbose', false);
disp(R2.dist.units(:, {'unit', 'nTrials', 'llPerTrial', 'predMedian'}))
disp(groupsummary(R2.trials(R2.trials.fitted, :), 'dist_blockDelay'))
```

### One parameter with its SD across sessions

The block fits three simulated sessions and prints the
coefficient of the previous log lick time in the static regression of each session.

```matlab
Rs = cell(3, 1);
for k = 1:3
    Bk = ttRegSimulate('nTrials', 300, 'seed', 10 + k, 'session', sprintf('sim%d', k));
    Rs{k} = ttFitSessionAll(Bk, 'models', "quick", 'scoring', "none", 'verbose', false);
end
C = ttCollectFits(Rs);
disp(C.params(C.params.label == "mix" & C.params.param == "coef_T1", {'session', 'value', 'sd'}))
```

### Per-trial model quantities next to a neural measurement

The block joins the per-trial table of the recorded example session with a stand-in table of one
neural value per trial and prints the Spearman correlation of that value with the bias before the
trial.

```matlab
t = R.trials;
N = table(t.session, t.bpodTrial, randn(height(t), 1), 'VariableNames', {'session', 'bpodTrial', 'dff'});
J = innerjoin(t, N, 'Keys', {'session', 'bpodTrial'});
m = J.fitted & isfinite(J.reg_TR2_mix_biasLog);
disp(corr(J.reg_TR2_mix_biasLog(m), J.dff(m), 'Type', 'Spearman'))
```

### Scores against the shuffle control

The block fits the regressions to the simulated session and to
two shuffled copies, and prints the within-session correlation and the log density for the session
and for the copies.

```matlab
R3 = ttFitSessionAll(B, 'models', "regression", 'scoring', "shuffle", 'nShuffle', 2, 'verbose', false);
disp(R3.fits(R3.fits.unit == "session", {'label', 'rLogAll', 'rLogAll_sh', 'lpdAll', 'lpdAll_sh'}))
```

### Example scripts

| script in `examples` | content | run time |
|---|---|---|
| `example_fit_session.m` | `ttFitSessionAll` on the recorded example session and on a simulated session with two delay blocks and before-cue covariates, the preset `"quick"`, the shuffle control | about 3 min. The default call on the recorded example session takes about 65 s and the preset `"quick"` 7 s |
| `example_rpe_session.m` | policy models with a reward prediction error on every trial fitted to the recorded example session: scores next to the static regression, learning rates, per-trial errors as CSV, figures, relation to a per-trial signal on single trials and in bins | about 1.5 min |
| `example_collect_sessions.m` | four session files fitted one by one, `ttCollectFits`, one parameter per session with its SD, join with another per-trial table | about 45 s |
| `example_join_neural.m` | join of the per-trial table with a simulated neural table, alignment check, within-session partial correlation with a null distribution | about 75 s |
| `example_fit_animal.m` | `ttFitAnimalAll` on a simulated animal with 4 sessions of 400 trials | about 6.5 min |
| `example_fit_dataset.m` | `ttFitDatasetAll` and `ttGroupCompare` on a simulated dataset of 6 animals in two groups | about 4 min |
| `example_cohort.m` | hierarchical regressions and group test on a simulated cohort | about 72 s |
| `example_session.m` | the policy models on the recorded example session | about 20 s |
| `example_simulated.m` | comparison of lick-time distributions and of policy models across simulated animals | about 35 min with a pool of two workers |
| `example_dataset.m` | template for a folder of recorded sessions: policy models and group comparison | depends on the data |

The run times are for one processor core unless a pool is named. The scripts write to the folder
`output` of the repository.

## Fits across sessions and animals

The functions of this part fit several sessions together. A single-session analysis with
`ttFitSessionAll` and `ttCollectFits` is complete without them.

### All sessions of one animal

`ttFitAnimalAll` fits all sessions of one animal in one call and shares three quantities across
the sessions.

```matlab
D = ttBuildDataset(root, "M01", 'pattern', fullfile('*', 'Session Data', '*.mat'));
R = ttFitAnimalAll(D, 'M01', 'outDir', fullfile(outDir, 'M01'), 'plot', true);
R.summary(:, {'session', 'phase', 'nFitted', 'rl_threshold_alpha_up', 'sreg_mix_coef_R1'})
```

`ttBuildDataset(root, animals)` reads a folder with one subfolder per animal. Without `'pattern'`
it reads the `.mat` files directly in `<root>/<animal>/`. The pattern of the block reads Bpod files
in `<root>/<animal>/<protocol>/Session Data/`. Sessions with fewer than 50 cued trials are not
loaded (`'minTrials'`). `ttFitAnimalAll` also accepts the folder `root` in place of `D`, with the
options of `ttBuildDataset` in `'buildOptions'`.

| shared quantity | models | sessions that share it |
|---|---|---|
| prior of the parameters, estimated from the fits of all sessions (empirical Bayes) | policy models | all sessions of the animal with at least 50 fitted trials (`'minTrials'`) |
| prior of the coefficients, centred on a fit to the pooled trials | static regressions | the sessions of one training phase |
| settings of the Kalman filter: the step variance of the bias, the noise variance, and the weight and rate of the early component | dynamic regressions | the sessions of one training phase. With two or more sessions in the phase the settings of a session are fitted on other sessions of the phase (`'regSettings'`, default `"auto"`) |

A **prior** states which parameter values are plausible before the data of a session are used. It
draws the estimates of a session with few trials towards the values of the other sessions.

`R.sessions` holds one session result per session, with the fields of the result of
`ttFitSessionAll`. `R.summary` has one row per session, and `R.trials`, `R.fits`, and `R.params`
are the tables of the sessions stacked. The option `'ebIter'` (default 8) limits the iterations of
the empirical-Bayes procedure. `ttPlotAnimalFit(R)` draws the parameters, coefficients, and scores
against the session number.

The call of the block takes about 8 min for 6 sessions of 250 trials on one processor core. The
policy models fit the sessions in parallel when a parallel pool is open.

### Training phases

A **training phase** is a label of a session that states its place in the training sequence of the
animal. `ttBuildDataset` assigns it in two steps from the required delays of the sessions.
`ttFitAnimalAll` and the hierarchical regressions read it from `D.sessions.phase`.

`ttClassifyStage` assigns a stage to every session.

| stage | rule |
|---|---|
| `cueAssociation` | one required delay at or below 0.15 s and fewer than 360 trials |
| `fixedDelay` | one required delay above 0.15 s, or at or below 0.15 s with 360 or more trials |
| `switching` | two or three required delays, each on at least 15 % of the trials, the smallest at least 0.5 s and the largest at least twice the smallest |
| `delayTraining` | any other set of required delays, such as a ramp of neighbouring values |
| `unclassified` | no information on the required delay |

`ttAssignPhases` then assigns the phase within each animal, in session order.

| phase | sessions |
|---|---|
| `cueAssoc` | cue-association sessions |
| `delayEarly`, `delayLate` | the first and the second half of the delay-training sessions |
| `fixedPre`, `fixedPost` | fixed-delay sessions before and after the first switching session (`fixed` for an animal without switching sessions) |
| `switching` | switching sessions |
| `other` | unclassified sessions |

A session with one required delay below the final required delay of the animal, followed by a
session with a larger one, is counted as delay training.

```matlab
D = ttBuildDataset(root, ["M01", "M02"], 'pattern', fullfile('*', 'Session Data', '*.mat'));
D.sessions(:, {'animal', 'session', 'sessionIndex', 'delayLevels', 'stage', 'phase'})
D = ttRestage(D, 'phaseOptions', {'delaySplit', 3});                           % delay training in three phases
D.sessions.phase(D.sessions.session == "M01_250222_155134") = "delayLate";     % a label set by hand
```

`ttRestage` recomputes stages and phases from the trials of the dataset, with the options of
`ttClassifyStage` in `'stageOptions'` and those of `ttAssignPhases` in `'phaseOptions'`
(`'delaySplit'`, `'fixedSplit'`). A label set by hand in `D.sessions.phase` is used by the fits
until the phases are assigned again.

`ttFitSessionAll` uses no training phase, because each session is fitted on its own. For sessions
fitted one by one, the phase is a label for grouping the sessions in a later analysis. It joins
with the collected per-session table on `session`.

```matlab
C = ttCollectFits(fitDir);
P = innerjoin(C.sessions, D.sessions(:, {'session', 'sessionIndex', 'stage', 'phase'}), 'Keys', 'session');
P(:, {'session', 'phase', 'nFitted', 'sreg_mix_coef_T1'})
```

A session with several required delays is fitted as one sequence of trials. The lick-time
distribution is fitted to the whole session and to every delay block, the set of trials with one
required delay, when the block has at least `'minBlock'` trials (default 80). The other models
receive the outcomes of the trials and no required delay.

### A dataset of several animals

`ttFitDatasetAll` calls `ttFitAnimalAll` for every animal of a dataset
and stacks the results.

```matlab
G = table(["M01"; "M02"; "M03"; "M04"], ["wt"; "wt"; "mut"; "mut"], 'VariableNames', {'animal', 'group'});
D = ttBuildDataset(root, G.animal, 'groups', G, 'pattern', fullfile('*', 'Session Data', '*.mat'));
R = ttFitDatasetAll(D, fullfile(outDir, 'dataset'), 'models', "quick");
T = ttGroupCompare(R.sessions, 'sreg_mix_coef_R1', 'mut', 'wt', 'by', 'phase')
```

`R.sessions` has one row per session and `R.trials` one row per trial, and `R.fits` and `R.params`
are the stacked tables. The files `sessions.csv`, `trials.csv`, `fits.csv`, `params.csv` and
`dataset_fits.mat` are written to the output folder, with one subfolder per animal. Animals are
fitted in parallel when a parallel pool is open. With `'resume', true` (default) an animal with
saved results is read from its files. The other options are passed to `ttFitAnimalAll`.

The group label of an animal (column `group`) is copied to the output tables and enters no fit.
`ttGroupCompare` compares a per-session measure between two groups with the animal as the unit:
per level of `'by'` it gives the difference of the group medians of the per-animal medians, a
bootstrap interval that resamples animals and then sessions, and a permutation p value over the
group labels of the animals. A level needs at least two animals per group.

### Hierarchical regression over a cohort

`ttFitCohort` fits all sessions of a cohort in one hierarchical
regression. The coefficients of a session are the sum of fixed effects of session labels such as
the training phase, a random effect of the animal, and a random effect of the session. A fixed
effect is shared by all sessions. A random effect is the deviation of one animal or one session,
treated as a draw from a normal distribution with an estimated SD.

```matlab
D = ttHierSimulate('nAnimals', 24, 'nTrials', 250, 'seed', 1);      % simulated cohort, in place of ttBuildDataset
H = ttFitCohort(D, fullfile(outDir, 'cohort'), 'pairs', ["L1_mut", "L1_wt"; "L2_mut", "L2_wt"], ...
    'groupOptions', {'stratum', "line", 'nPerm', 200}, 'verbose', false);
H.summary
H.group.tests(H.group.tests.coef == "all" & H.group.tests.phase == "all", :)
```

| step of `ttFitCohort` | function | result |
|---|---|---|
| static hierarchical regression | `ttHierFit` | `H.static`, `H.sessions`, `H.fixed`, `H.variance` |
| the same with a bias that follows a random walk within the session | `ttHierDyn` | `H.dynamic`, `H.sessionsDyn` |
| per-trial predictions | `ttHierPredict` | `H.trials` |
| group test, when `'pairs'` is given | `ttHierGroupTest` | `H.group` |

The steps are also called one by one.

```matlab
fit = ttHierFit(D, 'verbose', false);
dyn = ttHierDyn(D, fit, 'maxIter', 20, 'verbose', false);
[P, S] = ttHierPredict(D, fit);
T = ttHierCoefTable(fit);
G = ttHierGroupTest(D, fit, 'pairs', ["L1_mut", "L1_wt"; "L2_mut", "L2_wt"], 'stratum', "line", 'nPerm', 200);
fig = ttHierPlot(G, 'coefficients', ["intercept", "reward1"]);
```

`ttHierCoefTable` returns one row per session with every coefficient and its posterior SD. The
table has the layout that `ttGroupCompare` reads.

The group labels enter the group test only. `ttHierGroupTest` adds one term per pair of groups and
training phase to the fixed effects and tests it with a Wald test and with a permutation test that
permutes the group labels over the animals of the pair. `'stratum'` names a column of `D.sessions`
that holds a property shared by the two groups of a pair, such as the mouse line. With
`'refit', false` (default) the weights of the trials and the SDs of the random effects are taken
from the fit without group labels, for the observed labels and for every permutation. With
`'refit', true` they are estimated again with the observed labels and reused for the
permutations.

On cohorts simulated without a group effect, the joint permutation test of a pair rejected at the
0.05 level in 0.013 to 0.047 of the tests with `'refit', false` and in 0.20 of the tests with
`'refit', true` ([models.md](models.md#group-test)).

`ttHierFit` raises an error that names the terms when the fixed effects are linearly dependent
over the sessions, for example when every animal has the same sequence of sessions with one
session per training phase. The option `'fixedEffects'` selects fewer terms: `"phase+session"`
(default), `"phase"`, `"constant+session"`, or `"constant"`. `ttFitCohort` passes it in
`'fitOptions'`.

A dataset with one animal is fitted without the animal random effect. The option `'fitRows'` of
`ttHierFit` selects the rows that enter the fit, and the other rows are held-out trials, scored in
`fit.llHeldOut`.

## Recurrent network

The folder `python` holds an optional recurrent network (gated recurrent unit, GRU) that predicts
the lick time of every trial from the earlier trials of the session and the before-cue covariates.
It is trained across the animals of a dataset, and every trial is predicted by networks trained
without its animal. It reads the trial and session tables of a dataset as CSV files.

```matlab
writetable(D.trials, fullfile(outDir, 'trials.csv')); writetable(D.sessions, fullfile(outDir, 'sessions.csv'));
```

```
python -m ttgru.train --trials trials.csv --sessions sessions.csv --out gru
```

The prediction table `gru/predictions.csv` joins with the per-trial tables on `session` and
`trialNum`. Requirements, options, inputs, and outputs are in
[python/README.md](../python/README.md).
