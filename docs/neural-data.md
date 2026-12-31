# Combining fits with neural recordings

The per-trial tables of `ttFitSessionAll` and of the other wrappers hold, for every trial, the
**fitted quantities**: values that a fitted model assigns to the trial, such as the predicted lick
time, the bias, or the reward prediction error ([outputs.md](outputs.md)). The tables join with
per-trial measures from recordings or imaging of the same sessions on the session name and the
trial number. `examples/example_join_neural.m` runs the join, the alignment check, and a
within-session correlation with a null distribution on simulated data.

| term | definition |
|---|---|
| lick time | time from the cue to the first lick of the trial (s) |
| fitted trials | the cued trials of a session after the trials removed by `'dropFirst'`. The models are fitted to these trials |
| before-cue covariate | measurement of a trial that is complete when the cue starts, such as the number of licks before the cue |
| bias | intercept of a regression of log lick time, which drifts within the session in the dynamic regressions |
| early component | part of a model distribution that describes licks emitted soon after the cue at a constant rate |
| predicted median | median of the distribution that a model assigns to the lick time of a trial |

The models and the full list of terms are in [models.md](models.md#terms).

## Trial identity

A row of a per-trial table is keyed by `session` and `trialNum`. The column `bpodTrial` holds the
Bpod trial number.

| input of the fit | `trialNum` | `bpodTrial` |
|---|---|---|
| Bpod session file (`SessionData`) | Bpod trial number | Bpod trial number |
| processed session file (`S`) | position in the processed arrays, which start after `S.numTrimmedTrials(1)` trimmed trials | `trialNum + S.numTrimmedTrials(1)` |
| trial table or structure | the `trialNum` of the input, or 1 to n | the `bpodTrial` of the input, or `trialNum` |

An acquisition system that records the Bpod trial-start signal indexes its trials by the Bpod trial
number. The join key is then `session` and `bpodTrial`. Session names of the fit tables have the
form `<animal>_<yymmdd>_<HHMMSS>`, taken from the name of the behaviour file. The neural table
needs the same session names, or the wrapper is called with the option `'session'`.

```matlab
F = readtable(fullfile(outDir, 'M01_250221_155134_trials.csv'), 'TextType', 'string');
N = readtable('M01_250221_155134_neural.csv', 'TextType', 'string');   % session, bpodTrial, lickTimeNeural, rewardedNeural, preCue, ...
J = innerjoin(F, N, 'Keys', {'session', 'bpodTrial'});
```

### Alignment check

An offset in the trial numbering between the two tables pairs unrelated trials. The alignment is
checked before any analysis in three steps.

1. The first-lick time after the cue and the reward delivery of each trial are extracted from the
   neural file, from the lick-sensor and valve signals recorded by the acquisition system.
2. On the fitted trials of the joined table, `lickTime` is compared with the neural lick time and
   `rewarded` with the neural reward. In an aligned join the fraction of trials that agree within
   the time-stamp resolution of the two systems is close to 1.
3. As a shift control, the join is repeated with the neural trial numbers shifted by $-3$ to $3$
   trials, and the same fraction is computed. In an aligned join the fraction is largest at shift 0
   and at chance at every other shift. A maximum at another shift indicates an offset in the trial
   numbering, for example trimmed trials counted on one side only.

```matlab
shifts = -3:3; agree = nan(size(shifts));
for k = 1:numel(shifts)
    Ns = N; Ns.bpodTrial = Ns.bpodTrial - shifts(k);
    Js = innerjoin(F(F.fitted == 1, :), Ns, 'Keys', {'session', 'bpodTrial'});
    agree(k) = mean(abs(Js.lickTime - Js.lickTimeNeural) < 0.002 & Js.rewarded == Js.rewardedNeural);
end
```

### Trial order within the models

Every model works on the fitted trials of a session: the cued trials with a first lick, after the
trials removed by `'dropFirst'`. The previous trial of a model is the previous fitted trial. Trials
without a lick, no-cue trials, and dropped trials have `NaN` in all model columns and enter neither
the history terms nor the learning updates. Policy models do not update during their first 10
fitted trials (`'warmup'`), and the regressions give no prediction for the first three fitted
trials.

## Information used by the fitted quantities

The fitted quantities differ in the information that they use about trial $t$. The table lists,
for each column, the latest information that enters its value, given the fitted parameters.

| information used | columns |
|---|---|
| earlier trials of the session | `rl_<label>_est`, `rl_<label>_piEarly`, `rl_<label>_rho`, `reg_<label>_bias`, `reg_<label>_biasLog`, `reg_<label>_biasSD`, `reg_<label>_w`, `hier_w`, `hier_rate`, `hierDyn_bias`, `hierDyn_biasSD`, `hierDyn_w`, `hierDyn_rate` |
| earlier trials and, for a model with covariates, the before-cue covariates of the trial | `rl_<label>_uz`, `rl_<label>_timedMedian`, `rl_<label>_predMedian`, `rl_<label>_covTerm`, `sreg_<label>_mu`, `sreg_<label>_pred`, `reg_<label>_pred`, `hier_pred`, `hier_predTimed`, `hier_mu`, `hier_sd`, `hierDyn_pred`, `hierDyn_predTimed`, `hierDyn_mu`, `hierDyn_sd`, `gru_predMedian` |
| the cue of the trial | `preCue_<name>` |
| the lick of the trial | `dist_pEarly`, `dist_pEarlyBlock`, `dist_logLik`, `dist_pit`, `rl_<label>_resp`, `rl_<label>_surprise`, `rl_<label>_logLik`, `rl_<label>_pit`, `sreg_<label>_err`, `sreg_<label>_qExp`, `sreg_<label>_logLik`, `sreg_<label>_pit`, `reg_<label>_err`, `reg_<label>_qExp`, `reg_<label>_logLik`, `reg_<label>_pit`, `hier_qExp`, `hier_logLik`, `hier_cdf`, `hierDyn_qExp`, `hierDyn_logLik`, `hierDyn_cdf`, `gru_logLik`, `gru_cdf`, `reg_<label>_biasStep` |
| the outcome of the trial | `rl_<label>_delta`, `rl_<label>_step` |
| all trials of the session, later trials included | `reg_<label>_biasSmooth`, `reg_<label>_biasSmoothLog`, `reg_<label>_biasSmoothSD` |

A quantity of the first three rows is available before the lick of the trial and can be compared
with activity before the cue and before the lick. A quantity that uses the lick time or the outcome
of trial $t$ is defined after the lick or the outcome, and a comparison with earlier activity
includes the behaviour of the same trial through the fitted quantity.

The table describes the recursion of each model given its parameters. The parameters themselves are
fitted to the whole session: the distribution parameters, the policy parameters, the coefficients of
the static regressions, the session coefficients of the static hierarchical regression, and the
settings of the dynamic regressions when they are fitted on the session itself. A value in the first
rows of the table therefore depends on later trials through the parameter values. With
`ttFitAnimalAll` and two or more sessions in a training phase, the settings of the dynamic
regressions of a session come from other sessions of the phase (`reg_<label>_settingsMode` equal to
`"crossfold"`), and the filtered regression columns of that session depend on its earlier trials
only, apart from the centring constants of a model with covariates. The recurrent network predicts
every trial with networks trained without the animal of the trial.

## Confounds

Lick time and trial number are related both to the fitted quantities and to neural activity.

- Many fitted quantities are functions of the lick time of the same or the previous
  trial (`surprise`, `err`, `step`, `resp`, and through the history terms `uz` and `pred`). Neural
  activity in windows aligned to the cue or to the lick also depends on the lick time, because the
  windows contain different parts of the trial when the lick comes early or late.
- Fitted quantities such as the bias drift with the trial number within a session, and neural signals
  change slowly through photobleaching, baseline drift, and motivation. Two signals that both drift
  are correlated across trials without a trial-by-trial relation.

Both relations are addressed by a partial correlation within each session, with lick time and trial
number held constant, and by a null distribution that keeps the autocorrelation of the fitted
quantity.

## Within-session partial correlation

For each session, with a per-trial neural measure $y$ and a fitted quantity $x$, the steps are:

1. The fitted trials with finite $x$ and $y$ are kept, optionally restricted to rewarded or to
   unrewarded trials. A session with fewer than a minimum number of trials is left out (40 in the
   example script).
2. `rRaw` is the Spearman correlation of $x$ and $y$.
3. `rPartial` is the partial Spearman correlation: the ranks of $x$ and of $y$ are each regressed
   on an intercept and the ranks of lick time and trial number, and `rPartial` is the Pearson
   correlation of the residuals. It equals
   `partialcorr(x, y, [lickTime, trialNum], 'Type', 'Spearman')`. Ranks of lick time and of log
   lick time are identical.
4. For the circular-shift null, $x$ is shifted circularly across the trials of the session by $k$
   trials, with $k$ drawn uniformly from 10 to $n - 10$, and `rPartial` is recomputed with $y$ and
   the two control variables unchanged, 200 times. The shift keeps the autocorrelation of $x$ and
   removes its alignment with $y$. A session is above the null when `rPartial` lies outside the
   central 95 % of the shifted values. `nullMean` is the mean of the shifted values. A slowly
   drifting $x$ gives a wide null distribution.

Across sessions, a hierarchical bootstrap draws animals with replacement, then sessions with
replacement within each drawn animal, 2000 times. The statistic is the median over animals of the
animal median of `rPartial`. The 95 % interval is formed by the 2.5th and 97.5th percentiles of the
bootstrap values, and the p value is twice the smaller of the fractions of bootstrap values at or
below 0 and at or above 0. The same procedure applies to `rPartial - nullMean`.

### Example code

`examples/example_join_neural.m` fits nine simulated sessions of three animals, simulates a
per-trial neural table, joins the two, checks the alignment with the shift control, computes the
within-session partial correlations with the circular-shift null, and runs the hierarchical
bootstrap. The per-session computation for one fitted quantity and one neural measure is:

```matlab
J = innerjoin(F, N, 'Keys', {'session', 'bpodTrial'});
ses = unique(J.session); nShift = 200; rows = {};
for i = 1:numel(ses)
    t = sortrows(J(J.session == ses(i) & J.fitted == 1, :), 'trialNum');
    m = isfinite(t.reg_TR2_mix_biasLog) & isfinite(t.preCue); n = sum(m);
    if n < 40, continue; end
    x = t.reg_TR2_mix_biasLog(m); y = t.preCue(m); Z = [t.lickTime(m), t.trialNum(m)];
    r = partialcorr(x, y, Z, 'Type', 'Spearman');
    nl = nan(nShift, 1);
    for j = 1:nShift, nl(j) = partialcorr(circshift(x, randi([10, n - 10])), y, Z, 'Type', 'Spearman'); end
    rows{end+1} = table(t.animal(1), ses(i), n, r, mean(nl), r < prctile(nl, 2.5) | r > prctile(nl, 97.5), ...
        'VariableNames', {'animal', 'session', 'n', 'rPartial', 'nullMean', 'above'}); %#ok<AGROW>
end
R = vertcat(rows{:});
```

## Fibre photometry

A photometry recording is summarised per trial by the mean relative fluorescence change (ΔF/F) in
fixed windows. The table gives one set of windows for a dopamine sensor.

| measure | window | baseline |
|---|---|---|
| `preCue` | $[-1, 0)$ s from the cue | none (relative to the session baseline) |
| `cueResp` | $[0.3, 0.4)$ s from the cue | minus `preCue` |
| `periLick` | $[-0.05, 0)$ s from the first lick | minus `preCue` |
| `postLick` | $[0.35, 0.5)$ s from the first lick | minus `preCue` |
| `postLastLick` | $[0.35, 0.5)$ s from the last lick of the lick bout | minus `preCue` |

Measures and fitted quantities are paired by the information that they use. Measures before the
outcome (`preCue`, `cueResp`, `periLick`) are compared with quantities available before the lick:
the estimate of the required delay and the timed location of a policy model, the reward rate, the
weight of the early component, the predicted median, and the bias and prediction of a dynamic
regression. Measures after the outcome (`postLick`, `postLastLick`) are compared with quantities
computed from the outcome: the learning signal, the step of the learning rule, the surprise, the
change of the regression bias, and the prediction error of the regression, separately on rewarded
and on unrewarded trials.

## Spiking and calcium imaging

The procedure applies per neuron. For electrophysiological recordings a trial measure is the spike
count or rate of a unit in a window aligned to the cue or to the first lick. For calcium imaging it
is the mean ΔF/F of a cell in such a window, with a pre-cue baseline subtracted. The within-session
partial correlation and the circular-shift null are computed per neuron, as per photometry session.

- A window aligned to the cue can contain the first lick on trials with a short
  lick time. A window aligned to the lick contains lick-related motor activity. Holding lick time
  constant reduces these dependences, and part of them can remain.
- The fluorescence of a calcium indicator decays over hundreds of milliseconds to seconds, so a
  window after the lick can carry activity from before it, and a pre-cue window can carry activity
  from the previous trial.
- Neurons are nested in sessions and animals. The hierarchical bootstrap
  extends to three levels: animals, then sessions, then neurons. The fraction of neurons above the
  null is compared with the 5 % expected from the null alone.
- Many neurons, measures, and quantities are tested. Each summary states the
  number of tests.

The package contains no spike sorting, motion correction, cell extraction, or photometry processing.
It provides the per-trial behavioural quantities and the information that each one uses.
