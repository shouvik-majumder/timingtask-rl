# timingtask-rl

MATLAB functions that fit models of first lick times in the self-timed licking task (Yang et al.,
2025, Majumder et al., 2026). In the task a head-fixed mouse hears a cue and licks, and the first
lick after the cue is rewarded when it comes at or after a required delay. The lick time of a trial
is the time from the cue to the first lick (s). One call fits one session with every model family
and returns one table row per trial with the quantities of each model, for use next to recordings
or imaging of the same trials. Further functions fit all sessions of one animal, a dataset of
several animals, and hierarchical regressions over a cohort. A gymnasium implementation of the task
for training artificial agents is at
[shouvik-majumder/timingtask](https://github.com/shouvik-majumder/timingtask).

## Contents

| model family | model of the lick time of a trial | functions |
|---|---|---|
| Lick-time distributions | independent draws from one distribution, by default a mixture of a log-normal distribution (timed licks) and an exponential distribution (early licks) | `ttDistFamilies`, `ttDistCV` |
| Policy models | reinforcement-learning models: the lick time that the animal aims for follows the previous trial and a learning rule | `ttModel`, `ttFitSession`, `ttFitAnimal` |
| Static regressions | regression of log lick time on the lick times and outcomes of the previous trials and on measurements taken before the cue (before-cue covariates), with constant coefficients | `ttStaticRegFit` |
| Dynamic regressions | the same regression with a bias (intercept) that drifts within the session, estimated by a Kalman filter | `ttRegFitSessions` |
| Hierarchical regressions | the regression fitted to all sessions of a cohort, with coefficients that vary over sessions and animals | `ttHierFit`, `ttHierDyn`, `ttHierGroupTest` |
| Recurrent network | a gated recurrent unit (GRU) network run over the trials of a session, trained across animals (Python) | `python/ttgru` |

| document | content |
|---|---|
| [docs/usage.md](docs/usage.md) | installation, input data, calls, options, worked examples |
| [docs/models.md](docs/models.md) | terms, model definitions with equations, parameters, fitting procedures, scores |
| [docs/outputs.md](docs/outputs.md) | fields, files, and table columns of the results |
| [docs/neural-data.md](docs/neural-data.md) | use of the per-trial quantities with recordings or imaging |
| [python/README.md](python/README.md) | the recurrent network |

## Installation

MATLAB R2022a or later with the Optimization Toolbox and the Statistics and Machine Learning
Toolbox. The Parallel Computing Toolbox is optional.

```
git clone https://github.com/shouvik-majumder/timingtask-rl.git
```

```matlab
cd timingtask-rl
ttSetup                  % adds the folders of src to the path
```

The tests are run with `addpath tests`, then `run_tests` and `test_hier`.

## Usage

### One session

`ttFitSessionAll` reads one session and fits the lick-time distribution, the policy models, and the
static and dynamic regressions. The input is a Bpod session file (variable `SessionData`), a
processed session file (variable `S`), or a trial table with the lick time (s), the reward, and the
required delay (s) of every trial.

```matlab
root   = 'D:\data';                      % folder with one subfolder per animal
outDir = 'D:\fits';                      % folder for the results
file   = fullfile(root, 'M01', 'TimingTask', 'Session Data', 'M01_TimingTask_20250221_155134.mat');
```

```matlab
R = ttFitSessionAll(file, 'outDir', outDir, 'plot', true);
```

| field | content |
|---|---|
| `R.trials` | one row per trial: lick time, outcome, required delay, and the per-trial quantities of every model, such as the predicted lick time, the median of timed licks under a policy model, and the drifting bias of a dynamic regression |
| `R.fits` | one row per model: log-likelihood and prediction scores |
| `R.params` | one row per fitted parameter: value and standard deviation (SD) |

The call writes `<session>_fits.mat` (variable `R`) and `<session>_trials.csv` to `outDir`, and
six figures per session: lick times with the model quantities by trial, fitted densities, observed
against predicted lick times, scores, a check of the fitted distributions, and coefficients. By
default every model is fitted a second time on the first 70 % of the trials, and the scores in
`R.fits` are computed on the last 30 %.

```matlab
R.fits(R.fits.unit == "session", {'branch', 'label', 'llPerTrial', 'lpd30', 'rLog30', 'mae30'})
R.trials(101:105, {'trialNum', 'lickTime', 'rl_threshold_timedMedian', 'reg_TR2_mix_bias'})
R.params(R.params.label == "threshold", {'param', 'value', 'sd'})
```

| column of `R.fits` | meaning |
|---|---|
| `llPerTrial` | log-likelihood per trial of the fit to all trials |
| `lpd30` | log density of the observed lick time, mean over the last 30 % of the trials |
| `rLog30` | correlation of the log predicted lick time with the log observed lick time on the last 30 % |
| `mae30` | median absolute error of the predicted lick time on the last 30 % (s) |

A per-trial column is named `<family>_<model>_<quantity>`, with the family prefix `dist`
(lick-time distribution), `rl` (policy models), `sreg` (static regressions), or `reg` (dynamic
regressions). `rl_threshold_timedMedian` is the median of timed licks under the threshold-tracking
policy model (s), and `reg_TR2_mix_bias` is the bias of the dynamic regression as a lick time (s).

### Several sessions

Each session file is fitted by its own call. `ttCollectFits` stacks the saved results into one
table per kind.

```matlab
files = dir(fullfile(root, 'M01', 'TimingTask', 'Session Data', '*.mat'));
fitDir = fullfile(outDir, 'sessions');
for k = 1:numel(files)
    ttFitSessionAll(fullfile(files(k).folder, files(k).name), 'models', "quick", 'outDir', fitDir, 'verbose', false);
end
C = ttCollectFits(fitDir, 'write', true);
```

`C.sessions` has one row per session with one column per fitted parameter and score. `C.trials`,
`C.fits`, and `C.params` are the tables of the sessions stacked, keyed by `session` and `trialNum`.
`'write', true` saves them as `sessions.csv`, `trials.csv`, `fits.csv`, and `params.csv`. The
preset `"quick"` fits one model per family. The default preset `"all"` fits eleven models.

### Prediction errors on single trials

Three policy models compute a reward prediction error on every trial: the reward minus the reward
that the model expected before the outcome. The expected reward is a running average of the earlier
rewards (policy-gradient actor), a value learned by a critic (actor with a critic), or the value of
the lick time of the trial (step-shaped action value).

```matlab
base   = {'family', 'lnexp', 'timed', 'historyLearn', 'early', 'fixed'};
models = {[base, {'signal', 'rate', 'rule', 'pg'}], [base, {'signal', 'td', 'rule', 'pg'}], [base, {'rule', 'stepq'}]};
labels = ["rewardRate", "critic", "stepValue"];
Rp = ttFitSessionAll(file, 'models', "rl", 'policyModels', models, 'policyLabels', labels, 'staticModels', "mix", 'outDir', outDir);
```

| output | content |
|---|---|
| `Rp.trials.rl_<label>_rpe` | reward prediction error of every trial |
| `Rp.trials.rl_<label>_value` | expected reward before the outcome of every trial |
| `Rp.params`, rows `alpha_z`, `alpha_v` | learning rates of the session with their SD |
| `Rp.fits` | scores of each model next to the static regression (`sreg`, `mix`) |

`examples/example_rpe_session.m` runs the fit on one session, saves the per-trial errors, draws
them, and relates them to another per-trial signal, such as a recorded neural response, within
rewarded and within unrewarded trials. The lines to change for a new session are marked `CHANGE`.
The steps are described in
[docs/usage.md](docs/usage.md#prediction-errors-on-single-trials) and the models in
[docs/models.md](docs/models.md#prediction-errors-on-single-trials).

### Fits across sessions and animals

The functions below fit several sessions together. A single-session analysis is complete without
them.

`ttFitAnimalAll` fits all sessions of one animal in one call and shares priors and filter settings
across the sessions of the animal. The shared quantities are described in
[docs/usage.md](docs/usage.md#all-sessions-of-one-animal).

```matlab
D = ttBuildDataset(root, "M01", 'pattern', fullfile('*', 'Session Data', '*.mat'));
R = ttFitAnimalAll(D, 'M01', 'models', "quick", 'outDir', fullfile(outDir, 'M01'));
```

`ttFitDatasetAll` fits every animal of a dataset and stacks the results. Group labels of the animals
are copied to the output tables and enter no fit. `ttGroupCompare` compares a per-session measure
between two groups with the animal as the unit. The options are described in
[docs/usage.md](docs/usage.md#a-dataset-of-several-animals).

```matlab
G = table(["M01"; "M02"; "M03"; "M04"], ["wt"; "wt"; "mut"; "mut"], 'VariableNames', {'animal', 'group'});
D = ttBuildDataset(root, G.animal, 'groups', G, 'pattern', fullfile('*', 'Session Data', '*.mat'));
R = ttFitDatasetAll(D, fullfile(outDir, 'dataset'), 'models', "quick");
```

`ttFitCohort` fits all sessions of a cohort in one regression in which
the coefficients of a session depend on its training phase, on its animal, and on the session, and
it tests differences between groups of animals. The steps are described in
[docs/usage.md](docs/usage.md#hierarchical-regression-over-a-cohort).

```matlab
D = ttHierSimulate('nAnimals', 24, 'nTrials', 250, 'seed', 1);      % simulated cohort, in place of ttBuildDataset
H = ttFitCohort(D, fullfile(outDir, 'cohort'), 'pairs', ["L1_mut", "L1_wt"], 'groupOptions', {'nPerm', 200});
```

### Examples

| script in `examples` | content | run time |
|---|---|---|
| `example_fit_session.m` | one session: default call on the recorded example session, result tables, simulated session with before-cue covariates, preset `"quick"`, shuffle control | about 3 min |
| `example_rpe_session.m` | policy models with a reward prediction error on every trial: learning rates, per-trial errors, figures, relation to another per-trial signal | about 1.5 min |
| `example_collect_sessions.m` | several session files fitted one by one and collected into tables | about 45 s |
| `example_join_neural.m` | per-trial model quantities joined with a per-trial neural table | about 75 s |
| `example_fit_animal.m` | all sessions of one simulated animal | about 6.5 min |
| `example_fit_dataset.m` | simulated dataset of six animals in two groups, group comparison | about 4 min |
| `example_cohort.m` | hierarchical regressions and group test on a simulated cohort | about 72 s |

The scripts run from the repository folder after `ttSetup` and `addpath examples`, and write to
the folder `output`.

## Outputs

| output | rows | content |
|---|---|---|
| `R.trials`, `<session>_trials.csv` | trials | behaviour, before-cue covariates, and the per-trial quantities of every model |
| `R.fits` | models | number of parameters, log-likelihood, Bayesian information criterion (BIC), scores |
| `R.params` | fitted quantities | value and SD |
| `R.density` | lick times on a grid | fitted density of every model (1/s) |
| `C.sessions`, `sessions.csv` | sessions | one column per fitted parameter and score |
| `C.trials`, `trials.csv` | trials of all sessions | the per-trial tables stacked |
| `<session>_<figure>.png` | | six figures per session |
| `H.sessions`, `H.fixed`, `H.variance`, `H.group` | sessions, coefficients, variance components, group effects | results of the hierarchical regressions |

Every column is listed with its unit in [docs/outputs.md](docs/outputs.md).

## Package layout

```
ttSetup.m          adds the folders of src to the path
src/data           session loading, dataset structure, training phases, before-cue covariates, simulated datasets
src/dist           lick-time distributions
src/policy         policy models: definition, likelihood, priors, fits, held-out scores, parameter recovery
src/regression     static and dynamic regressions
src/hier           hierarchical regressions and group test
src/wrappers       ttFitSessionAll, ttCollectFits, ttFitAnimalAll, ttFitDatasetAll
src/groups         group comparison and per-session parameter tables
src/plots          figures
examples           scripts on simulated data and on the recorded example session
tests              run_tests.m, test_hier.m
data               example_session.mat
python             recurrent network (ttgru)
docs               documentation
```

## References

Harrison, P. J. and Stevens, C. F. (1976). Bayesian forecasting. *Journal of the Royal Statistical
Society, Series B* 38, 205-247.

Majumder, S., Hirokawa, K., Yang, Z., Jain, A., Paletzki, R., Gerfen, C. R., Fontolan, L.,
Romani, S., Yasuda, R. and Inagaki, H. K. (2026). Complementary roles of cell-type-specific
plasticity in shaping neocortical dynamics for learning action timing. *Nature Communications* 17,
8353. https://doi.org/10.1038/s41467-026-74869-1

Meinhold, R. J. and Singpurwalla, N. D. (1989). Robustification of Kalman filter models. *Journal
of the American Statistical Association* 84, 479-486.

Pearce, J. M. and Hall, G. (1980). A model for Pavlovian learning: variations in the effectiveness
of conditioned but not of unconditioned stimuli. *Psychological Review* 87, 532-552.
https://doi.org/10.1037/0033-295X.87.6.532

Rauch, H. E., Tung, F. and Striebel, C. T. (1965). Maximum likelihood estimates of linear dynamic
systems. *AIAA Journal* 3, 1445-1450. https://doi.org/10.2514/3.3166

Williams, R. J. (1992). Simple statistical gradient-following algorithms for connectionist
reinforcement learning. *Machine Learning* 8, 229-256. https://doi.org/10.1007/BF00992696

Yang, Z., Inagaki, M., Gerfen, C. R., Fontolan, L. and Inagaki, H. K. (2025). Integrator dynamics
in the cortico-basal ganglia loop for flexible motor timing. *Nature* 649, 1244-1253.
https://doi.org/10.1038/s41586-025-09778-2

## License

MIT License ([LICENSE](LICENSE)).
