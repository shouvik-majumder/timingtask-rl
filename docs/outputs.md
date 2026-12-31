# Outputs

The wrappers return result structures and write files. Every table column is listed with its
unit. For a per-trial column of a model the tables also state which information about the trial
the value uses: the earlier trials, the cue, the lick, or the outcome. The models are defined in
[models.md](models.md) and the calls in [usage.md](usage.md).

| function | result | content |
|---|---|---|
| `ttFitSessionAll` | `R` | fits of one session |
| `ttCollectFits` | `C` | the tables of several session results stacked |
| `ttFitAnimalAll` | `R` | one session result per session of the animal, a per-session summary, and the stacked tables |
| `ttFitDatasetAll` | `R` | the stacked tables of all animals of a dataset |
| `ttFitCohort` | `H` | hierarchical regressions of a dataset, with result tables and an optional group test |

## Terms

| term | definition |
|---|---|
| lick time | time from the cue to the first lick of the trial (s) |
| required delay | time after the cue before which a lick earns no reward (s) |
| cued trial | trial with a cue, a first lick after the cue, and a defined required delay |
| fitted trials | the cued trials of a session after the trials removed by `'dropFirst'`. The models are fitted to these trials |
| delay block | the trials of a session that share one required delay |
| training phase | label of a session that states its place in the training sequence of the animal |
| before-cue covariate | measurement of a trial that is complete when the cue starts, such as the number of licks before the cue |
| timed component | part of a model distribution that describes licks timed relative to the cue (log-normal) |
| early component | part of a model distribution that describes licks emitted soon after the cue at a constant rate (exponential) |
| bias | intercept of a regression: the predicted log lick time at average trial history |
| predicted median | median of the distribution that a model assigns to the lick time of a trial |
| SD | standard deviation. A posterior SD is the SD of the uncertainty about a fitted quantity |
| whole-session fit | fit of a model to all fitted trials of the session |

The full list of terms is in [models.md](models.md#terms).

## Files

Session names have the form `<animal>_<yymmdd>_<HHMMSS>`. The files are written when an output
folder is given (`'outDir'`, or the second argument of `ttFitDatasetAll` and `ttFitCohort`).

| file | written by | content |
|---|---|---|
| `<session>_fits.mat` | `ttFitSessionAll`, `ttFitAnimalAll` | variable `R`, the result structure of the session |
| `<session>_trials.csv` | `ttFitSessionAll`, `ttFitAnimalAll` | `R.trials`, one row per trial of the session |
| `<session>_<figure>.png` | `ttFitSessionAll`, `ttFitAnimalAll` with `'plot', true` | figures of `ttPlotSessionFit`: `overview`, `density`, `prediction`, `scores`, `pit`, `coef` |
| `<animal>_summary.csv` | `ttFitAnimalAll` | `R.summary`, one row per session |
| `<animal>_summary.mat` | `ttFitAnimalAll` | variables `summary`, `fits`, `params`, `trials`, `prior`, `static`, `settings` |
| `<animal>_<figure>.png` | `ttFitAnimalAll` with `'plot', true` | figures of `ttPlotAnimalFit`: `policy`, `regression`, `covariates`, `scores` |
| `<animal>/` | `ttFitDatasetAll` | one subfolder per animal with the files of `ttFitAnimalAll` |
| `sessions.csv`, `trials.csv`, `fits.csv`, `params.csv` | `ttCollectFits` with `'write'` | `C.sessions`, `C.trials`, `C.fits`, `C.params` |
| `sessions.csv`, `trials.csv`, `fits.csv`, `params.csv` | `ttFitDatasetAll` | `R.sessions`, `R.trials`, `R.fits`, `R.params` |
| `dataset_fits.mat` | `ttFitDatasetAll` | variable `R` |
| `hier_sessions.csv`, `hierDyn_sessions.csv` | `ttFitCohort` | `H.sessions`, `H.sessionsDyn` |
| `hier_trials.csv` | `ttFitCohort` | `H.trials` |
| `hier_fixed.csv`, `hier_variance.csv`, `hier_scale.csv`, `hier_summary.csv` | `ttFitCohort` | `H.fixed`, `H.variance`, `H.scale`, `H.summary` |
| `hier_groupEffects.csv`, `hier_groupTests.csv` | `ttFitCohort` with `'pairs'` | `H.group.effects`, `H.group.tests` |
| `hier_fits.mat` | `ttFitCohort` | variable `H` |
| `hier_fixed.png`, `hier_groupEffects.png` | `ttFitCohort` with `'plot', true` | figures of `ttHierPlot` |

The CSV files store logical columns as 1 and 0, which `readtable` reads as numbers.
`logical(T.fitted)` gives a logical index.
`ttCollectFits` stacks the results of several sessions.

```matlab
L = load(fullfile(outDir, 'M01_250221_155134_fits.mat'), 'R'); R = L.R;      % one session
T = readtable(fullfile(outDir, 'M01_250221_155134_trials.csv'), 'TextType', 'string');
S = readtable(fullfile(outDir, 'M01_summary.csv'), 'TextType', 'string');     % per-session summary
```

## Session result

`ttFitSessionAll` returns the structure `R` of one session. `ttFitAnimalAll` holds one such
structure per session in `R.sessions`.

| field | content |
|---|---|
| `R.session`, `R.animal` | names |
| `R.trials` | per-trial table, one row per trial of the session |
| `R.fits` | per-fit table, one row per fitted model and unit |
| `R.params` | parameter table, one row per fitted quantity |
| `R.split` | predictions of the fit on the first 70 % of the fitted trials (scoring modes `"split"` and `"both"`), an empty table otherwise |
| `R.density` | mean fitted or predictive density of every model on a grid of lick times |
| `R.dist` | lick-time distribution: `family`, `units`, `params`, `curves` |
| `R.rl` | one element per policy model: `label`, `shortName`, `description`, `names`, `theta`, `sd`, `prior`, `exitflag` |
| `R.sreg` | one element per static regression: `label`, `name`, `S` (session row of `ttStaticRegFit`), `info` |
| `R.reg` | one element per dynamic regression: `label`, `name`, `S` (session row of `ttRegFitSessions`), `settings` |
| `R.settings` | options, model lists, trial counts, covariates, scoring mode, run time |

In the column names, `<label>` is the label of a model. The labels of the preset `"all"` are
`static`, `policyGradient`, `threshold`, `thresholdPreCue` (policy models, prefix `rl_`), `t`, `mix`,
`t_cov`, `mix_cov` (static regressions, prefix `sreg_`), and `TR2_mix`, `TR2_mix_cov`, `TR2_log_t`
(dynamic regressions, prefix `reg_`).

### Per-trial table

`R.trials` has one row per trial of the session, in `trialNum` order, including the trials that
are not fitted. The key of a row is `session` and `trialNum`. Trials that are not fitted have `NaN`
in every model column. The regression columns start at the fourth fitted trial, the first design
row. Every model column comes from the fit to all fitted trials of the session.

The column "information used" of the per-trial tables states the latest information about the
trial that enters the value, given the fitted parameters.

| entry | information |
|---|---|
| earlier trials | lick times and outcomes of the earlier fitted trials of the session |
| cue | the before-cue covariates of the trial |
| lick | the lick time of the trial |
| outcome | the outcome of the trial |
| session | all trials of the session, later trials included |

The parameters themselves are fitted to the whole session.

#### Trial identification and behaviour

| column | meaning | unit |
|---|---|---|
| `animal` | animal name | |
| `session` | session name | |
| `trialNum` | position of the trial in the loaded trial arrays. Bpod file: the Bpod trial number. Processed file: the position in the processed arrays, which start after the trimmed trials. Table or structure input: the `trialNum` of the input, or 1 to n | |
| `bpodTrial` | Bpod trial number. Processed file: `trialNum` plus `S.numTrimmedTrials(1)` (equal to `trialNum` when the field is absent). Bpod file: equal to `trialNum` | |
| `lickTime` | time from the cue to the first lick, `NaN` without a lick | s |
| `outcome` | 0 early lick, 1 reward, 2 no response, 3 no-cue trial. A Bpod file can also give 4 (`RewardStim`), 5 (`NoReward`), 6 (`LateLick`), and `NaN` for excluded trials (non-task trials, calibration trials, the five trials after a manual water delivery) | |
| `rewarded` | `outcome` equal to 1 | |
| `delay` | required delay of the trial | s |
| `cued` | outcome 0 or 1, a first lick after the cue, and a defined delay | |
| `noCue` | `outcome` equal to 3 | |
| `dropped` | among the first `dropFirst` trials of the session, counted over all trials in `trialNum` order | |
| `fitted` | `cued` and not `dropped`. Every model is fitted to these trials | |
| `fitIndex` | position among the fitted trials, 1 to n (`NaN` for trials that are not fitted) | |
| `last30` | fitted trial with `fitIndex` above round(0.7 n) | |

#### Before-cue covariates

The columns `preCue_<name>` hold the raw covariate values of the trial, before any transform. The
definitions and transforms are in [models.md](models.md#before-cue-covariates). A column is `NaN`
where the input does not provide the covariate.

| column | unit | information used |
|---|---|---|
| `preCue_tSession`, `preCue_cueInterval`, `preCue_stopLickPeriod`, `preCue_stopLickTimer`, `preCue_sinceLastLick`, `preCue_preSample`, `preCue_itiDuration` | s | cue |
| `preCue_nLicks`, `preCue_itiLicks` | count | cue |
| `preCue_itiLickRate` | 1/s | cue |

#### Distribution columns

| column | meaning | unit | information used |
|---|---|---|---|
| `dist_pEarly` | posterior probability of the early component given the lick time, session fit | | lick |
| `dist_pEarlyBlock` | the same under the fit of the delay block of the trial (`NaN` outside a block) | | lick |
| `dist_logLik` | log density of the lick time under the session fit | log(1/s) | lick |
| `dist_blockDelay` | delay level of the block of the trial (`NaN` outside a block) | s | |
| `dist_pit` | distribution function of the session fit at the lick time | | lick |

#### Policy-model columns

| column | meaning | unit | information used |
|---|---|---|---|
| `rl_<label>_timedMedian` | $e^{u_z(t)}$, median of the timed component | s | earlier trials, and cue for a model with before-cue terms |
| `rl_<label>_uz` | $u_z(t)$, timed location with history and before-cue terms | log s | earlier trials, and cue for a model with before-cue terms |
| `rl_<label>_covTerm` | before-cue term of the timed location, $z_t^\top b$ (0 without before-cue terms) | log s | cue |
| `rl_<label>_est` | intercept of the timed location before the trial, minus `m_z` when the model has a margin. For the threshold rule this is the estimate of the required delay $B_t$. `NaN` for the rule `bayes` | log s | earlier trials |
| `rl_<label>_piEarly` | $\pi_t$, weight of the early component (`NaN` for the family `ln`) | | earlier trials |
| `rl_<label>_predMedian` | median of the policy $p(\tau_t)$ | s | earlier trials, and cue for a model with before-cue terms |
| `rl_<label>_rho` | $\bar r_{t-1}$, reward rate before the trial | | earlier trials |
| `rl_<label>_resp` | posterior probability of the early component given the lick | | lick |
| `rl_<label>_surprise` | $\log\tau_t$ minus the mean of $\log\tau$ under the policy of trial $t$ | log s | lick |
| `rl_<label>_logLik` | $\log p(\tau_t)$ | log(1/s) | lick |
| `rl_<label>_pit` | distribution function of the policy at the lick time | | lick |
| `rl_<label>_delta` | $\delta_t$, learning signal of the trial | | outcome |
| `rl_<label>_value` | expected reward before the outcome: reward rate before the trial (signals `rate`, `unsigned`), critic value $V$ (`td`), $Q(\tau_t)$ (`q`, rule `stepq`). `NaN` for a model without a per-trial error | | earlier trials, and lick for `q` and `stepq` |
| `rl_<label>_rpe` | signed reward prediction error that drives the update of the timed location ([models.md](models.md#learning-signal)). `NaN` for the rules `threshold` and `bayes` and for a timed location that does not learn | | outcome |
| `rl_<label>_step` | $\Delta_t$, move of the timed intercept after the trial (0 during warmup and for models without learning). For the rule `bayes`, $u_z(t) - u_z(t-1)$ | log s | outcome |

#### Static-regression columns

| column | meaning | unit | information used |
|---|---|---|---|
| `sreg_<label>_mu` | location $\mu_t = x_t^\top \theta$ | log s | earlier trials, and cue for a model with covariates |
| `sreg_<label>_pred` | median of the fitted distribution of the trial | s | earlier trials, and cue for a model with covariates |
| `sreg_<label>_err` | $\log\tau_t - \log \mathrm{pred}_t$ | log s | lick |
| `sreg_<label>_qExp` | posterior probability of the early component given the lick (0 for one-component models) | | lick |
| `sreg_<label>_logLik` | log density of the lick time | log(1/s) | lick |
| `sreg_<label>_pit` | distribution function at the lick time | | lick |

#### Dynamic-regression columns

| column | meaning | unit | information used |
|---|---|---|---|
| `reg_<label>_pred` | median of the predictive distribution of the trial | s | earlier trials, and cue for a model with covariates |
| `reg_<label>_bias` | bias term before the trial as a lick time, $e^{\mathrm{bias}}$: the median of timed licks at average trial history | s | earlier trials |
| `reg_<label>_biasLog` | bias term before the trial | log s | earlier trials |
| `reg_<label>_biasSD` | posterior SD of the bias term before the trial | log s | earlier trials |
| `reg_<label>_w` | weight of the early component before the trial (constant within the session for the default models, 0 for one-component models) | | earlier trials |
| `reg_<label>_err` | $\log\tau_t - \log \mathrm{pred}_t$ | log s | lick |
| `reg_<label>_qExp` | posterior probability of the early component given the lick (0 for one-component models) | | lick |
| `reg_<label>_logLik` | log predictive density of the lick time | log(1/s) | lick |
| `reg_<label>_pit` | predictive distribution function at the lick time | | lick |
| `reg_<label>_biasStep` | bias term after the trial minus bias term before the trial | log s | lick |
| `reg_<label>_biasSmooth` | bias term given all trials of the session, as a lick time | s | session |
| `reg_<label>_biasSmoothLog` | bias term given all trials of the session | log s | session |
| `reg_<label>_biasSmoothSD` | SD of the bias term given all trials of the session | log s | session |

The units of the bias columns are those of a model on the log scale. For a model on the scale of
seconds (`<regressors><lags>_sec_<noise>`) the bias term, its step and its SD are in s.

### Per-fit table

`R.fits` has one row per fitted model and unit. The distribution has one row for the session and
one per delay block. Every other model has one row with the unit `"session"`.

| column | meaning | unit |
|---|---|---|
| `session` | session name | |
| `branch` | `"dist"`, `"rl"`, `"sreg"`, or `"reg"` | |
| `model` | family name, `shortName` of the policy model, or name of the regression | |
| `label` | label used in the column names | |
| `unit` | `"session"` or the delay block (`"delay 1.00 s"`) | |
| `nTrials` | trials of the fit: fitted trials, or design rows for the regressions | |
| `nParam` | number of fitted parameters (`NaN` for the dynamic regressions) | |
| `logLik` | sum over the trials of the fit of the log density of the lick time, whole-session fit | log(1/s) |
| `llPerTrial` | `logLik` divided by `nTrials` | log(1/s) |
| `BIC` | Bayesian information criterion, $-2\,\mathrm{logLik} + \mathrm{nParam} \log(\mathrm{nTrials})$ (`NaN` for the dynamic regressions) | |
| `mae30` | median absolute error of the predicted median on the scored trials of the last 30 % | s |
| `r30` | correlation of the predicted median with the lick time on the same trials | |
| `rLog30` | correlation of the log predicted median with the log lick time on the same trials | |
| `lpd30` | mean log density of the lick time on the same trials | log(1/s) |
| `nScored30` | number of scored trials of the last 30 % | |
| `maeAll`, `rLogAll`, `lpdAll`, `nScoredAll` | the same scores of the whole-session fit on all fitted trials, and their number | s, none, log(1/s), count |
| `mae30_sh`, `r30_sh`, `rLog30_sh`, `lpd30_sh` | scores of the shuffled copies on the last 30 %, mean over the copies (`NaN` without copies) | as the scores of the session |
| `maeAll_sh`, `rLogAll_sh`, `lpdAll_sh` | scores of the whole-session fits of the shuffled copies on all fitted trials, mean over the copies (scoring mode `"shuffle"`, `NaN` otherwise) | as the scores of the session |
| `heldOut` | true when the scores on the last 30 % come from the fit on the first 70 % | |
| `scoring` | scoring mode of the fit: `"split"`, `"shuffle"`, `"both"`, or `"none"` | |
| `nShuffle` | number of shuffled copies behind the columns with the suffix `_sh` | |

The scores are defined in [models.md](models.md#scores). Rows of delay blocks have `NaN` scores.

| scoring mode | `mae30`, `r30`, `rLog30`, `lpd30` | columns with the suffix `_sh` |
|---|---|---|
| `"split"` | fit on the first 70 %, scored on the last 30 % | `NaN` |
| `"both"` | fit on the first 70 %, scored on the last 30 % | scores on the last 30 % of copies fitted on their first 70 %. The columns with `All` are `NaN` |
| `"shuffle"` | whole-session fit, scored on the last 30 % of its own trials | scores of the whole-session fits of the copies |
| `"none"` | whole-session fit, scored on the last 30 % of its own trials | `NaN` |

### Split predictions

`R.split` has one row per fitted trial for the scoring modes `"split"` and `"both"`.

| column | meaning | unit |
|---|---|---|
| `session`, `trialNum` | key of the trial | |
| `lickTime` | lick time | s |
| `inFit` | the trial is one of the fitting trials of the fit on the first 70 % | |
| `scored` | the trial is a scored trial of the last 30 % | |
| `dist_pred`, `<branch>_<label>_pred` | predicted median under the fit on the first 70 % | s |
| `dist_logLik`, `<branch>_<label>_logLik` | log density of the lick time under the fit on the first 70 % | log(1/s) |

### Parameter table

`R.params` has one row per fitted quantity, with the columns `session`, `branch`, `model`, `unit`,
`param`, `value`, `sd`, and `label`. `sd` is `NaN` for a quantity without an SD.

| branch | rows (`param`) | `sd` |
|---|---|---|
| `dist` | per unit: `median_s` (s), `width_log` (log s), `rate_per_s` (1/s), `weight_exp`, `predMedian_s` (median of the fitted mixture, s) | none |
| `rl` | the parameters of the model (names in [models.md](models.md#parameters)) and `exitflag` of the optimiser | posterior SD of every parameter (`ttPosteriorSD`), `NaN` for a parameter at a bound |
| `sreg` | `scale` (log s), `nu`, `wExp`, `rateExp` (1/s), `tau` (prior SD of the coefficients), and the coefficients `coef_bias`, `coef_T<lag>`, `coef_R<lag>`, `coef_<covariate>` | SD of every coefficient |
| `reg` | the settings `p0Bias`, `p0Hist`, `vBias`, `s2`, `nu`, `wExp`, `rateExp`, `biasSmoothMean` (session mean of the smoothed bias, log s), and the coefficients `coef_bias`, `coef_T<lag>`, `coef_R<lag>`, `coef_<covariate>` after the last trial | posterior SD of every coefficient after the last trial, given the settings |

The coefficients of the static regressions and of the dynamic regressions with covariates are in
log s per unit of the regressor. The coefficients of the dynamic regressions without covariates
are in log s per SD of the regressor (`'scaling'`, `"pooled"`). `R.params` holds no scores. The
scores of every model are in `R.fits`.

### Density table

`R.density` has the column `x` (lick time, s) and one column per model: `dist`, `rl_<label>`,
`sreg_<label>`, `reg_<label>`. A column holds the mean over the fitted trials of the fitted or
predictive density of the model at `x` (1/s).

### Model structures

| field | content |
|---|---|
| `R.dist.family` | family name |
| `R.dist.units` | one row per fit: `unit`, `delayLevel` (s), `nTrials`, `nParam`, `logLik`, `llPerTrial`, `BIC`, `predMedian` (s), `theta` (unconstrained parameters, JSON), `summary` (JSON) |
| `R.dist.params` | `unit`, `param`, `value` |
| `R.dist.curves` | one table per fit: the fitted density and its timed and early components on a grid of lick times |
| `R.rl(k).theta`, `sd` | parameters and posterior SD in the order of `names` |
| `R.rl(k).prior` | description of the prior: the default of `ttPrior`, or the empirical-Bayes prior of the animal |
| `R.sreg(k).S` | session row of `ttStaticRegFit`: `priorMode`, `tau`, `nRows`, `nFitRows`, `coefNames`, `coef`, `coefSD`, `coefPrior`, `coefCentre`, `scale`, `nu`, `wExp`, `rateExp`, `logLik`, and scores |
| `R.sreg(k).info` | prior of the group: `group`, `sessions`, `tau`, `evidence` (one value per candidate `tau`), `pool` (pooled fit) |
| `R.reg(k).S` | session row of `ttRegFitSessions`: `settingsMode`, scores, the settings, `coefNames`, `coef`, `coefSD`, `coefCentre`, `coefScale`, `biasSmoothMean`, `settingsJson` |
| `R.reg(k).settings` | the fitted settings: `model`, `mode`, `group`, `fitSessions`, `applySessions`, `nFitRows`, `p0`, `v`, `s2`, `nu`, `eta`, `rate`, `nW`, `nR`, `gap`, `objective`, `info` (regressor means and SDs, starting coefficients) |

### Settings

`R.settings` records the call: `source`, `animal`, `session`, `dropFirst`, `nTrials`, `nCued`,
`nFitted`, `distFamily`, `minBlock`, `models`, `policyModels`, `policyLabels`, `policyShortNames`,
`prior`, `nStarts`, `regModels`, `regSettings`, `staticModels`, `staticFitRows`,
`covariatesAvailable`, `skipped` (models left out because no covariate column is available),
`scoring`, `shuffle`, `nShuffle` (number of shuffled copies fitted, 0 in the modes without copies),
`shuffleSeed`, `nFitSplit` (number of fitting trials of the fit on the first 70 %), `runtime_s`,
`created`, and `matlab`. A session result of `ttFitAnimalAll` also has `sessionIndex`, `stage`,
`phase`, and `ebIter`, and has no `runtime_s`.

## Collected results

`ttCollectFits` reads the files `<session>_fits.mat` of a folder and its subfolders, or takes a
cell array of session results, and returns the structure `C`. Rows are ordered by animal and
session. Every session enters once, and two results with the same session name raise the error
`ttCollectFits:duplicateSession`.

| field | content |
|---|---|
| `C.sessions` | one row per session: `session`, `animal`, `file`, `nTrials`, `nCued`, `nFitted`, `scoring`, and one column per fitted quantity and score, named `<branch>_<label>_<param>` and `<branch>_<label>_<score>` (`dist_<param>` and `dist_<score>` for the lick-time distribution), with the values of `R.params` and `R.fits` of the session |
| `C.trials` | `R.trials` of all sessions, one row per trial, keyed by `session` and `trialNum` |
| `C.fits` | `R.fits` of all sessions |
| `C.params` | `R.params` of all sessions, with `value` and `sd` |
| `C.files` | files read (empty for a cell array) |
| `C.skipped` | files that match the pattern and hold no session result |

The tables are stacked over the union of the columns of the sessions. A column that is absent from
a session, such as a model that was not fitted or a covariate that was not recorded, is `NaN`
there. With `'write', true` the tables are written to the folder as `sessions.csv`, `trials.csv`,
`fits.csv` and `params.csv`. A folder name in `'write'` selects another folder.

The score columns of `C.sessions` hold the scores of `R.fits` of the session.

## Animal result

| field | content |
|---|---|
| `R.animal` | animal name |
| `R.sessions` | cell array with one session result per session |
| `R.summary` | per-session table, one row per session |
| `R.trials`, `R.fits`, `R.params` | the tables of the sessions stacked |
| `R.prior` | one element per policy model: `label`, `shortName`, `prior` (empirical-Bayes prior: mean `mu`, precision `w`, limits of the precision `wMin` and `wMax`, `names`, `source`) |
| `R.static` | one element per static regression: `label`, `name`, `info` (per training phase: prior SD `tau`, `evidence` per candidate value, pooled fit) |
| `R.settings` | `source`, `animal`, `nSessions`, `dropFirst`, `distFamily`, `minBlock`, `models`, `policyModels`, `policyLabels`, `nStarts`, `ebIter`, `minTrials`, `regModels`, `regSettings`, `regGroups`, `staticModels`, `staticFitRows`, `covariatesAvailable`, `skipped`, `scoring`, `shuffle`, `nShuffle`, `shuffleSeed`, `runtime_s`, `created`, `matlab` |

### Per-session table

| column | meaning | unit |
|---|---|---|
| `animal`, `session` | names | |
| `sessionIndex` | position of the session among the sessions of the animal in the dataset | |
| `stage`, `phase` | training stage and phase of the session | |
| `group` | group label of the animal, present when the dataset has it. It enters no fit | |
| `nTrials`, `nCued`, `nFitted` | trial counts | |
| `nDelayBlocks` | number of delay blocks fitted separately | |
| `dist_median_s` | median of the timed component of the session fit | s |
| `dist_weightEarly` | weight of the early component of the session fit | |
| `dist_llPerTrial`, `rl_<label>_llPerTrial`, `reg_<label>_llPerTrial` | log-likelihood per trial of the whole-session fit | log(1/s) |
| `reg_<label>_ll30` | score `ll30` of `ttRegFitSessions` for the whole-session fit: mean log predictive density on the last 30 % of the trials | log(1/s) |
| `reg_<label>_settingsMode` | scheme of the settings of the dynamic regression: `"self"`, `"crossfold"`, or `"pooled"` | |
| `<branch>_<label>_<param>` | one column per row of `R.params` with the unit `"session"`: the value of the quantity (`dist_<param>` for the distribution). The SDs are in `R.params` | as in `R.params` |
| `<branch>_<label>_<score>` | one column per score of `R.fits`: `llPerTrial`, `mae30`, `r30`, `rLog30`, `lpd30`, `maeAll`, `rLogAll`, `lpdAll`, and with shuffled copies the columns with the suffix `_sh` (`dist_<score>` for the distribution) | as in `R.fits` |

## Dataset result

| field | content |
|---|---|
| `R.sessions` | the per-session tables of all animals stacked. A column that is absent for an animal is `NaN` |
| `R.trials` | the per-trial tables of all animals stacked, with `group`, `sessionIndex`, and `phase` after `animal` |
| `R.fits`, `R.params` | the per-fit and parameter tables stacked, with `animal` and `group` before `session` |
| `R.failed` | table with `animal` and `message` for every animal whose fit raised an error |
| `R.settings` | `animals`, `options`, `resume`, `runtime_s`, `created`, `matlab` |

### Group comparison table

`ttGroupCompare(P, measure, groupA, groupB)` returns one row per level of the option `'by'`
(default `phase`) that has at least two animals in each group.

| column | meaning |
|---|---|
| `measure`, `level` | name of the measure, and level of the `'by'` column |
| `groupA`, `groupB` | group labels |
| `nAnimalsA`, `nAnimalsB`, `nSessionsA`, `nSessionsB` | counts of animals and sessions with a finite measure |
| `medianA`, `medianB` | median over the animals of the group of the per-animal median of the measure |
| `diff` | `medianA` minus `medianB` |
| `ci_lo`, `ci_hi` | 2.5th and 97.5th percentile of `diff` over bootstrap replicates (`'nBoot'`, default 2000) that draw animals within each group, then sessions within each animal, with replacement |
| `p_perm` | fraction of permutations of the per-animal medians between the groups (`'nPerm'`, default 2000) with an absolute difference at or above the observed one |

The option `'transform'` applies a function to the measure before the medians are taken, and the
table is in the transformed unit.

## Cohort result

`ttFitCohort` returns the structure `H`.

| field | content |
|---|---|
| `H.static` | fit structure of `ttHierFit` |
| `H.dynamic` | fit structure of `ttHierDyn` (empty when not fitted) |
| `H.sessions`, `H.sessionsDyn` | per-session coefficient tables of the two fits |
| `H.trials` | per-trial predictions of the two fits |
| `H.fixed` | fixed effects |
| `H.variance` | SD of the random effects |
| `H.scale` | phase effects of the scale parameters |
| `H.group` | output of `ttHierGroupTest` (empty without `'pairs'`) |
| `H.summary` | one row per fit |
| `H.files`, `H.options` | paths of the files written, options of the call |

### Per-session coefficient tables

`H.sessions` (static fit) and `H.sessionsDyn` (fit with a random-walk intercept) have one row per
session. `ttHierCoefTable` returns the same table from a fit structure.

| column | meaning | unit |
|---|---|---|
| columns of `D.sessions` | `animal`, `session`, `sessionIndex`, `phase`, `group`, and the other session columns of the dataset | |
| `nRows`, `nFitRows` | design rows of the session, and design rows that entered the fit | |
| `unit` | unit of the upper random-effect level, the animal by default | |
| `intercept`, `intercept_sd` | posterior mean and SD of the intercept of the session | log s |
| `<regressor>`, `<regressor>_sd` | posterior mean and SD of the slope of the session for every regressor: `logLick<lag>`, `reward<lag>`, `preCue_<name>`, `logTrialNum`, `cumRewards` | log s per SD of the regressor |
| `sigma` | SD of the timed component of the session (`scale` and `nu` for the Student-t model) | log s |
| `pi` | weight of the early component of the session | |
| `lambda` | rate of the early component of the session | 1/s |
| `stepSD` | SD of the per-trial step of the intercept (`H.sessionsDyn`) | log s per trial |

For the fit with a random-walk intercept the coefficients are the filtered means and SDs after the
last fitting row of the session.

### Per-trial table

`H.trials` has one row per trial of `D.trials`, keyed by `session` and `trialNum`, with `animal`
and `lickTime`. The columns `hier_<q>` come from the static fit and the columns `hierDyn_<q>` from
the fit with a random-walk intercept. Trials without a design row have `NaN`.

| column `<q>` | meaning | unit | information used |
|---|---|---|---|
| `inFit` | the row entered the fit | | |
| `pred` | median of the predictive distribution | s | earlier trials, cue |
| `predTimed` | $e^{\mu_t}$, median of the timed component | s | earlier trials, cue |
| `mu` | location of the timed component | log s | earlier trials, cue |
| `sd` | SD of the timed component of the predictive distribution, or scale of the t distribution | log s | earlier trials, cue |
| `w`, `rate` | weight and rate of the early component of the session (0 and `NaN` for the Student-t model) | none, 1/s | |
| `qExp` | posterior probability of the early component given the lick | | lick |
| `logLik` | log predictive density of the lick time | log(1/s) | lick |
| `cdf` | predictive distribution function at the lick time | | lick |
| `bias`, `biasSD` | mean and SD of the intercept before the trial (`hierDyn_` only) | log s | earlier trials |

The static fit predicts a row from the posterior of the session coefficients given all fitting rows
of the session. The fit with a random-walk intercept predicts each row before the update of the
filter with that row.

### Fixed effects, variances, and summary

| table | columns | unit |
|---|---|---|
| `H.fixed` | `coef` (coefficient), `term` (column of $f_s$), `estimate`, `se`, `lo95`, `hi95` (estimate ± 1.96 se, static fit), `estimateDyn` | log s (intercept) or log s per SD of the regressor (slopes), per unit of the term |
| `H.variance` | `model` (`"static"`, `"dynamic"`), `parameter` (coefficient, `logSigma`, `logitPi`, `logLambda`, `logScale`, or intercept step), `level` (`"upper"`, `"session"`, `"trial"`), `phase` (`"all"` or a phase), `sd` | log s, log s per SD, or log units of the scale parameter |
| `H.scale` | `model`, `phase`, `logSigma`, `logitPi`, `logLambda` (or `logScale`, `nu`), `stepSD` (dynamic) | log units, `stepSD` in log s per trial |
| `H.summary` | `model`, `nSessions`, `nRows`, `nFitRows`, `llFit`, `llHeldOut` (mean log predictive density of the lick time), `nIter`, `seconds` | `llFit` and `llHeldOut` in log(1/s) |

### Group test

| table | columns |
|---|---|
| `H.group.effects` | one row per pair, phase, and coefficient: `groupA`, `groupB`, `stratum`, `phase`, `coef`, `estimate` (first group minus second group), `se`, `lo95`, `hi95`, `z`, `pWald`, `nAnimalsA`, `nAnimalsB`, `nSessionsA`, `nSessionsB`, `sdPerm` (SD of the estimate over the permutation draws), `pPerm`, `nPerm` (draws kept) |
| `H.group.tests` | joint tests: `groupA`, `groupB`, `coef` (`"all"` or a coefficient), `phase` (`"all"` or a phase), `chi2`, `df`, `pWald`, `pPerm`, `nPerm` |

`H.group.fit` is the fit structure of the model with the group terms, and `H.group.pairs`,
`H.group.coefficients` and `H.group.options` record the call. An estimate is in log s for the
intercept and in log s per SD of the regressor for a slope.

### Fit structures

| structure | fields |
|---|---|
| `H.static` (`ttHierFit`) | `names`, `fixedNames`, `phases`, `B`, `seB`, `covB`, `fixed`, `variance`, `sdUpper`, `sdSession`, `scale` (`phase`, `sd`), `sessions` (with `theta`, `thetaSD`, `sigma`, `pi`, `lambda`, `unit`, `unitEffect`), `units` (animal effects), `standardisation`, `nRows`, `nFitRows`, `llFit`, `llHeldOut`, `history`, `nIter`, `converged`, `change`, `options`, `state` |
| `H.dynamic` (`ttHierDyn`) | `names`, `fixedNames`, `phases`, `B`, `fixed`, `variance`, `sdSession`, `step` (`phase`, `stepSD`), `scale`, `sessions` (with `theta`, `thetaSD`, `theta0`, `sigma`, `pi`, `lambda`, `stepSD`), `objective`, `objective0`, `llFit`, `llHeldOut`, `nIter`, `funcCount`, `exitflag`, `gradCheck`, `options`, `dynOptions`, `standardisation`, `nRows`, `nFitRows`, `state` |

The fields are described in the help of the two functions and in
[models.md](models.md#hierarchical-regressions).

## Figures

`ttPlotSessionFit(R)` draws the figures of a session result, and `ttPlotAnimalFit(R)` those of an
animal result. With `'outDir'` the figures are saved as PNG files and closed.

| figure of `ttPlotSessionFit` | content |
|---|---|
| `overview` | one panel per model family: lick times by trial with the required delay and, per model, the median of the timed component (policy models), the predicted median (static regressions), or the bias term as a lick time (dynamic regressions, solid line from earlier trials, dashed line given all trials of the session) |
| `density` | per model: histogram of the lick times of the fitted trials and the mean fitted or predictive density (`R.density`) |
| `prediction` | per model: observed lick time against the predicted median on the scored trials, on log axes, with the correlation of the log values |
| `scores` | one row per model: mean log density of the lick time and correlation of the log predicted median with the log lick time. Filled circles show the session and open circles the mean over the shuffled copies |
| `pit` | per model: histogram of the model distribution function at the observed lick times of the fitted trials. A calibrated model gives a uniform histogram |
| `coef` | coefficients with ± 1.96 SD: history weights of the timed location of the policy models, history coefficients of the static and dynamic regressions, and the covariate coefficients of every model that has them |

The figure titles state the scoring mode. The scored trials are those of the fit on the first 70 %
for `"split"` and `"both"`, the last 30 % of the fitted trials under the whole-session fit for
`"none"`, and all fitted trials under the whole-session fit for `"shuffle"`. The option
`'branches'` of `ttPlotSessionFit` also accepts `dist`, `rl`, `reg`, and `summary`, which give one
figure per model family and a summary figure.

| figure of `ttPlotAnimalFit` | content |
|---|---|
| `policy` | one panel per parameter of one policy model against session index, with ± 1.96 SD |
| `regression` | one panel per coefficient of one static regression, its scale and the weight of the early component, and the session mean of the smoothed bias of every dynamic regression |
| `covariates` | one panel per covariate: its coefficient in every model with covariates |
| `scores` | mean log density of the lick time and correlation of the log predicted median with the log lick time per model against session index |

Sessions are placed by `sessionIndex`, and runs of sessions of one phase alternate between a white
and a grey background with the phase name at the top.
