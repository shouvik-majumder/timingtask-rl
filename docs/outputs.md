# Outputs

`ttFitSessionAll` returns one result structure `R` per session. `ttFitAnimalAll` returns a
structure that holds one such result per session together with a per-session summary table. This
page lists the files written, the fields of the result structures and every column of the
per-trial and per-session tables. Model definitions are in [models.md](models.md).

## Files

With `'outDir'` the wrappers write the following files. Session names have the form
`<animal>_<yymmdd>_<HHMMSS>`.

| file | written by | content |
|---|---|---|
| `<session>_fits.mat` | both wrappers | variable `R`, the result structure of the session |
| `<session>_trials.csv` | both wrappers | `R.trials`, one row per trial of the session |
| `<session>_dist.png`, `_rl.png`, `_reg.png`, `_summary.png` | both wrappers with `'plot', true` | figures of `ttPlotSessionFit` |
| `<animal>_summary.csv` | `ttFitAnimalAll` | `R.summary`, one row per session |
| `<animal>_summary.mat` | `ttFitAnimalAll` | variables `summary`, `fits`, `params`, `prior`, `settings` |

`ttPlotSessionFit(R)` draws the figures of a loaded result. The figures show, per branch, the lick
times with the required delay and the model quantities against trial number, the fitted lick-time
densities, and predicted against observed lick time on the last 30 % of the fitted trials.

## Loading

```matlab
L = load(fullfile(outDir, 'M01_250221_155134_fits.mat'), 'R'); R = L.R;      % one session
T = readtable(fullfile(outDir, 'M01_250221_155134_trials.csv'), 'TextType', 'string');

f = dir(fullfile(outDir, '*_trials.csv'));                                     % all sessions in a folder
T = cell(numel(f), 1);
for k = 1:numel(f), T{k} = readtable(fullfile(f(k).folder, f(k).name), 'TextType', 'string'); end
T = vertcat(T{:});

S = readtable(fullfile(outDir, 'M01_summary.csv'), 'TextType', 'string');     % per-session summary
```

The CSV files store logical columns as 1 and 0, which `readtable` reads as numbers. Use
`logical(T.fitted)` where a logical index is needed. Files of different sessions have the same
columns when they were fitted with the same model lists, so they can be stacked with `vertcat`.

## Per-trial table

`R.trials` has one row per trial of the session, in `trialNum` order, including trials that are not
fitted. The key of a row is `session` and `trialNum`. `ttFitAnimalAll` stacks the tables of all
sessions in `R.trials`.

### Trial identification and behaviour

| column | meaning | units |
|---|---|---|
| `animal` | animal name | |
| `session` | session name, `<animal>_<yymmdd>_<HHMMSS>` | |
| `trialNum` | position of the trial in the loaded trial arrays. Bpod file: the Bpod trial number. Processed file: the position in the processed arrays, which start after the trimmed trials. Table or structure input: the input's `trialNum`, or 1 to n | |
| `bpodTrial` | Bpod trial number. Processed file: `trialNum` plus `S.numTrimmedTrials(1)` (equal to `trialNum` when the field is absent). Bpod file: equal to `trialNum` | |
| `lickTime` | time from the cue to the first lick, `NaN` without a lick | s |
| `outcome` | 0 early lick, 1 reward, 2 no response, 3 no-cue trial. A Bpod file can also give 4 (`RewardStim`), 5 (`NoReward`), 6 (`LateLick`), and `NaN` for excluded trials (non-task trials, calibration trials, the five trials after a manual water delivery) | |
| `rewarded` | `outcome` equal to 1 | |
| `delay` | required delay of the trial | s |
| `cued` | outcome 0 or 1, a first lick after the cue and a defined delay | |
| `noCue` | `outcome` equal to 3 | |
| `dropped` | among the first `dropFirst` trials of the session, counted over all trials in `trialNum` order | |
| `fitted` | `cued` and not `dropped`. Every model is fitted to these trials | |
| `fitIndex` | position among the fitted trials, 1 to n (`NaN` for trials that are not fitted) | |
| `last30` | fitted trial with `fitIndex` above round(0.7 n) | |

### Distribution columns

| column | meaning | units | defined |
|---|---|---|---|
| `dist_pEarly` | posterior probability of the early component given the lick time, session fit | | after the lick |
| `dist_pEarlyBlock` | the same under the fit of the trial's delay block (`NaN` outside a block) | | after the lick |
| `dist_logLik` | log density of the lick time under the session fit | log(1/s) | after the lick |
| `dist_blockDelay` | delay level of the trial's block (`NaN` outside a block) | s | |

The distribution parameters are fitted to all fitted trials of the session or block.

### Policy-model columns

One set of columns per policy model, prefixed `rl_<label>_`. The default labels are `static`,
`policyGradient` and `threshold` (see [models.md](models.md#model-names)).

| column | meaning | units | defined |
|---|---|---|---|
| `rl_<label>_timedMedian` | median of the timed component, $e^{u_z}$ | s | before the trial |
| `rl_<label>_uz` | timed location $u_z$, history terms included | log s | before the trial |
| `rl_<label>_est` | intercept of the timed location minus the margin `m_z` when the model has one. For the threshold rule, the delay estimate. `NaN` for the `bayes` rule | log s | before the trial |
| `rl_<label>_piEarly` | weight of the early component on the trial (`NaN` for family `ln`) | | before the trial |
| `rl_<label>_predMedian` | median of the policy | s | before the trial |
| `rl_<label>_rho` | reward rate after the previous fitted trial (0 on the first fitted trial) | | before the trial |
| `rl_<label>_resp` | posterior probability of the early component given the lick | | after the lick |
| `rl_<label>_surprise` | log lick time minus the mean of log lick time under the policy | log s | after the lick |
| `rl_<label>_logLik` | log density of the lick time under the policy | log(1/s) | after the lick |
| `rl_<label>_delta` | learning signal of the trial, $r_t - \bar r_t$ for signal `rate`, where $\bar r_t$ includes the trial's reward | | after the outcome |
| `rl_<label>_step` | move of the timed intercept after the trial (0 during the first 10 fitted trials and for models without learning) | log s | after the outcome |

### Regression columns

One set of columns per regression, prefixed `reg_<label>_`. The default labels are `TR2_mix` and
`TR2_log_t`.

| column | meaning | units | defined |
|---|---|---|---|
| `reg_<label>_pred` | median of the predictive distribution from the earlier trials | s | before the trial |
| `reg_<label>_bias` | bias term before the trial as a lick time, exp(bias) for log-scale models: the median of timed licks at average trial history | s | before the trial |
| `reg_<label>_biasLog` | bias term before the trial | log s | before the trial |
| `reg_<label>_w` | weight of the exponential component before the trial (0 for one-component models) | | before the trial |
| `reg_<label>_err` | log lick time minus log `pred` | log s | after the lick |
| `reg_<label>_qExp` | posterior probability of the exponential component given the lick (0 for one-component models) | | after the lick |
| `reg_<label>_logLik` | log predictive density of the lick time | log(1/s) | after the lick |
| `reg_<label>_biasStep` | change of the bias term after the trial | log s | after the outcome |

### Value conventions

- Before the trial: computed from the fitted parameters or settings and from the earlier fitted
  trials of the session. These values do not use the lick time or the outcome of the trial itself.
- After the lick, after the outcome: the value uses the trial's own lick time or reward.
- The policy parameters, the distribution parameters and the regression settings in `"self"` mode
  are fitted to all fitted trials of the session.
- Lags refer to fitted trials. The previous trial of trial $t$ in every model is the previous fitted
  trial, which may be several Bpod trials earlier.

### NaN rules

- Trials that are not fitted (`fitted` false) have `NaN` in every model column.
- Regression columns start at the fourth fitted trial, the first design row.
- `dist_pEarlyBlock` and `dist_blockDelay` are `NaN` for trials outside a delay block, and for all
  trials of a session with one delay level.
- `rl_<label>_piEarly` is `NaN` for the family `ln`, `rl_<label>_est` for the `bayes` rule.
- `ttFitAnimalAll`: a session with fewer than `minTrials` fitted trials (default 50) has `NaN` in
  the policy-model columns. A session with fewer than 30 fitted trials is not fitted at all and has
  no result.

## Per-fit table

`R.fits` has one row per fit.

| column | meaning | units |
|---|---|---|
| `session` | session name | |
| `branch` | `"dist"`, `"rl"` or `"reg"` | |
| `model` | family name, policy `shortName` or regression name | |
| `label` | label used in the column names | |
| `unit` | `"session"` or the delay block, for example `"delay 1.00 s"` | |
| `nTrials` | trials in the fit (design rows for the regressions) | |
| `nParam` | number of parameters (`NaN` for the regressions) | |
| `logLik` | sum of the per-trial log densities over the trials of the fit | log(1/s) |
| `llPerTrial` | `logLik / nTrials` | log(1/s) |
| `BIC` | $-2\,$`logLik` $+$ `nParam` $\log$ `nTrials` (`NaN` for the regressions) | |
| `mae30` | median absolute error of the predicted median on the last 30 % of the fitted trials (`NaN` for delay blocks) | s |
| `r30` | Pearson correlation of the predicted median with the lick time on the same trials (`NaN` for a constant prediction) | |
| `nScored30` | trials scored for `mae30` and `r30` | |

The predicted median is the median of the fitted distribution (`dist`), `rl_<label>_predMedian` and
`reg_<label>_pred`.

## Parameter table

`R.params` has one row per fitted quantity, with columns `session`, `branch`, `model`, `unit`,
`param` and `value`.

| branch | `param` values |
|---|---|
| `dist` | the summary of the family (for `ln_exp`: `median_s`, `width_log`, `rate_per_s`, `weight_exp`) and `predMedian_s` |
| `rl` | the parameter names of the model (see [models.md](models.md#parameters)) and `exitflag` of `fmincon` |
| `reg` | the settings `p0Bias`, `p0Hist`, `vBias`, `s2`, `nu`, `wExp`, `rateExp` and the scores of `ttRegFitSessions`: `ll`, `mae`, `rLog` (design rows 21 to n) and `ll30`, `mae30`, `rLog30` (last 30 % of the trials) |

## Other fields of the session result

| field | content |
|---|---|
| `R.session`, `R.animal` | names |
| `R.dist` | `family`, `units` (one row per fit: `unit`, `delayLevel` (s), `nTrials`, `nParam`, `logLik`, `llPerTrial`, `BIC`, `predMedian` (s), `theta` and `summary` as JSON text), `params`, `curves` (per fit, a table of `x` (s) and the densities `total`, `timed`, `early` (1/s)) |
| `R.rl(k)` | `label`, `shortName`, `description`, `names` (parameter names), `theta` (fitted values in the order of `names`), `prior` (description of the prior), `exitflag` |
| `R.reg(k)` | `label`, `name`, `S` (one-row table of `ttRegFitSessions` with scores and settings), `settings` (fitted settings with `info.b0`, `info.mu`, `info.sd`) |
| `R.settings` | `source`, `animal`, `session`, `dropFirst`, `nTrials`, `nCued`, `nFitted`, `distFamily`, `minBlock`, `policyModels`, `policyLabels`, `policyShortNames`, `prior`, `nStarts`, `regModels`, `regSettings`, `created`, `matlab`, and `runtime_s` (`ttFitSessionAll`) or `sessionIndex`, `stage`, `phase`, `ebIter` (`ttFitAnimalAll`) |

## Per-session summary

`R.summary` of `ttFitAnimalAll` (also `<animal>_summary.csv`) has one row per fitted session.

| column | meaning | units |
|---|---|---|
| `animal`, `session`, `sessionIndex` | identification, `sessionIndex` the order of the session within the animal | |
| `stage` | `cueAssociation`, `delayTraining`, `fixedDelay`, `switching` or `unclassified` (`ttClassifyStage`) | |
| `phase` | `cueAssoc`, `delayEarly`, `delayLate`, `fixedPre`, `switching`, `fixedPost`, `fixed` or `other` (`ttAssignPhases`) | |
| `nTrials`, `nCued`, `nFitted` | trials, cued trials, fitted trials | |
| `nDelayBlocks` | delay blocks fitted on their own | |
| `dist_median_s` | median of the fitted lick-time distribution of the session (both components) | s |
| `dist_weightEarly` | weight of the exponential component (`ln_exp`) | |
| `dist_llPerTrial` | log-likelihood per trial of the session fit | log(1/s) |
| `rl_<label>_llPerTrial` | log-likelihood per trial of the policy model | log(1/s) |
| `rl_<label>_mae30`, `rl_<label>_r30` | `mae30` (s) and `r30` of the policy model | |
| `reg_<label>_llPerTrial` | mean log predictive density over the design rows | log(1/s) |
| `reg_<label>_ll30` | mean log predictive density on the last 30 % of the trials | log(1/s) |
| `reg_<label>_mae30`, `reg_<label>_r30` | `mae30` (s) and `r30` of the regression | |
| `reg_<label>_settingsMode` | `"self"` or `"crossfold"` | |

`R.prior(k)` holds, per policy model, the `label`, the `shortName` and the prior used: the
empirical-Bayes prior of `ttFitAnimal` (fields `mu`, `w`, `names`, `source`) or the default prior.
`R.settings` holds the options of the call.

## Outputs of the across-animal pipeline

The lower-level functions write to `<outDir>/fits` and `<outDir>/results`.

| file | written by | content |
|---|---|---|
| `fits/<animal>_<shortName>.mat` | `ttFitAll`, `ttFitAnimal` | variable `Res`: `params` (one row per session: parameters, `logLik`, `llPerTrial`, `BIC`, `AIC`, `exitflag`, `nFit` and the columns of `D.sessions`), `trials` (one row per fitted trial: `session`, `sessionIndex`, `trialNum`, `tau`, `R`, `delay`, `loglik`, `timedMedian`, `resp`, `delta`, `rho`, `predMedian`, `predMeanLog`, `pit`, `u_<channel>`, `step_<channel>`), `prior`, `model`, `eb`, `fitOptions` |
| `fits/ttFitAll.log` | `ttFitAll` | timing and failures |
| `results/dist_units.csv`, `dist_byPhase.csv`, `dist_winners.csv`, `dist_components.csv` | `ttDistCV`, `ttDistSummary` | distribution comparison |
| `results/heldOut_sessions.csv` | `ttHeldOut` | held-out scores per session and model |
| `results/compare_params.csv`, `compare_insample.csv`, `compare_heldout.csv`, `compare_contrasts.csv` | `ttCompare` | model comparison |
| `results/updateTest_sessions.csv`, `updateTest_byPhase.csv` | `ttUpdateTest` | update test |
| `results/recovery_<shortName>.csv`, `recovery_summary.csv` | `ttRecovery` | parameter recovery |

In `Res.trials` the column `rho` is the reward rate after the trial, which differs from
`rl_<label>_rho` of the wrappers by one trial.
