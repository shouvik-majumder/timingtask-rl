# Combining fits with neural recordings

The per-trial tables of `ttFitSessionAll` and `ttFitAnimalAll` hold, for every trial, quantities of
the fitted models (see [outputs.md](outputs.md)). This page describes how to join them with
per-trial measures from simultaneously recorded data, which fitted quantities can be compared with
activity before the outcome of a trial, how the dependence of both on lick time and trial number
is controlled, and the within-session correlation procedure used for fibre photometry of dopamine.
`examples/example_join_neural.m` runs the procedure on simulated data.

## Trial identity

A row of the fit table is keyed by `session` and `trialNum`. The column `bpodTrial` holds the Bpod
trial number.

| input of the fit | `trialNum` | `bpodTrial` |
|---|---|---|
| Bpod session file (`SessionData`) | Bpod trial number | Bpod trial number |
| processed session file (`S`) | position in the processed arrays, which start after `S.numTrimmedTrials(1)` trimmed trials | `trialNum + S.numTrimmedTrials(1)` |
| trial table or structure | the input's `trialNum`, or 1 to n | the input's `bpodTrial`, or `trialNum` |

Neural acquisition systems usually record a Bpod trial-start signal, so the neural trial index is
the Bpod trial number. Join on `session` and `bpodTrial` in that case. Session names of the fit
tables have the form `<animal>_<yymmdd>_<HHMMSS>`, taken from the behaviour file name. Give the
neural table the same session names, or pass `'session'` to the wrapper.

```matlab
F = readtable(fullfile(outDir, 'M01_250221_155134_trials.csv'), 'TextType', 'string');
N = readtable('M01_250221_155134_neural.csv', 'TextType', 'string');   % session, bpodTrial, lickTimeNeural, rewardedNeural, preCue, ...
J = innerjoin(F, N, 'Keys', {'session', 'bpodTrial'});
```

### Alignment check

An offset in the trial numbering between the two tables pairs unrelated trials. Check the
alignment before any analysis:

1. From the neural file, extract the first-lick time after the cue and the reward delivery of each
   trial (from the lick sensor and valve signals recorded by the acquisition system).
2. On the fitted trials of the joined table, compare `lickTime` with the neural lick time and
   `rewarded` with the neural reward. The fraction of trials that agree within the timestamp
   resolution of the two systems should be close to 1.
3. Shift control: repeat the join with the neural trial numbers shifted by $-3$ to $3$ trials and
   compute the same fraction. The fraction should be largest at shift 0 and fall to chance at every
   other shift. A maximum at another shift indicates an offset in the trial numbering, for example
   trimmed trials counted on one side only.

```matlab
shifts = -3:3; agree = nan(size(shifts));
for k = 1:numel(shifts)
    Ns = N; Ns.bpodTrial = Ns.bpodTrial - shifts(k);
    Js = innerjoin(F(F.fitted == 1, :), Ns, 'Keys', {'session', 'bpodTrial'});
    agree(k) = mean(abs(Js.lickTime - Js.lickTimeNeural) < 0.002 & Js.rewarded == Js.rewardedNeural);
end
```

### Trial order within the models

Every model works on the fitted trials of a session (cued trials with a first lick, after
`dropFirst`). The previous trial of a model is the previous fitted trial. Trials without a lick,
no-cue trials and dropped trials have `NaN` in all model columns and do not enter the history terms
or the learning updates. Policy models do not update during their first 10 fitted trials (`warmup`),
and the regressions give no prediction for the first three fitted trials.

## Timing of the fitted quantities

The quantities differ in the information they use about trial $t$. A quantity defined before the
trial uses the fitted parameters and the earlier fitted trials only, and can be compared with
activity before the cue and before the lick. A quantity that uses the lick time or the outcome of
trial $t$ is defined only after the lick or the outcome, and comparisons with earlier activity mix
the trial's own behaviour into the measure.

| defined | columns |
|---|---|
| before the trial | `rl_<label>_timedMedian`, `rl_<label>_uz`, `rl_<label>_est`, `rl_<label>_piEarly`, `rl_<label>_predMedian`, `rl_<label>_rho`, `reg_<label>_pred`, `reg_<label>_bias`, `reg_<label>_biasLog`, `reg_<label>_w` |
| after the lick | `rl_<label>_resp`, `rl_<label>_surprise`, `rl_<label>_logLik`, `reg_<label>_err`, `reg_<label>_qExp`, `reg_<label>_logLik`, `dist_pEarly`, `dist_pEarlyBlock`, `dist_logLik` |
| after the outcome | `rl_<label>_delta`, `rl_<label>_step`, `reg_<label>_biasStep` |

The trial-by-trial recursion of every model is causal. The parameters are fitted to the whole
session: the policy parameters, the distribution parameters, and the regression settings in
`"self"` mode. A value defined before trial $t$ therefore depends on later trials through the
parameter values. With `ttFitAnimalAll` and two or more sessions in a phase, the regression settings
of a session come from other sessions of the phase (`reg_<label>_settingsMode` `"crossfold"`), and
the regression columns of that session depend on its earlier trials only.

## Confounds

Lick time and trial number are related both to the fitted quantities and to neural activity.

- Lick time. Many fitted quantities are functions of the lick time of the same or the previous
  trial (`surprise`, `err`, `step`, `resp`, and through the history terms `uz` and `pred`). Neural
  activity in windows aligned to the cue or the lick also depends on the lick time, because the
  windows contain different parts of the trial when the lick comes early or late.
- Trial number. Fitted quantities such as the bias drift within a session, and neural signals drift
  through slow changes of the signal (photobleaching, baseline drift, motivation). Two signals that
  both drift are correlated across trials without a trial-by-trial relation.

The photometry analysis controls both by a partial correlation within each session with lick time
and trial number held constant, and tests it against a null that keeps the autocorrelation of the
fitted quantity.

## Within-session partial correlation

Per session, epoch response $y$ and fitted quantity $x$:

1. Keep the fitted trials with finite $x$ and $y$, optionally restricted to rewarded or to
   unrewarded trials. Skip sessions with fewer than a minimum number of trials (40 in the dopamine
   analysis of the dynamic-regression quantities, 20 in that of the policy latents).
2. Spearman correlation `rRaw` of $x$ and $y$.
3. Partial Spearman correlation `rPartial`: the ranks of $x$ and of $y$ are each regressed on an
   intercept and the ranks of lick time and trial number, and `rPartial` is the Pearson correlation
   of the residuals. This equals `partialcorr(x, y, [lickTime, trialNum], 'Type', 'Spearman')`.
   Ranks of lick time and of log lick time are identical.
4. Circular-shift null: $x$ is shifted circularly across the trials of the session by $k$ trials,
   $k$ drawn uniformly from 10 to $n - 10$, and `rPartial` is recomputed with $y$ and the
   covariates unchanged, 200 times. The shift keeps the autocorrelation of $x$ and breaks its
   alignment with $y$. The session is above the null when `rPartial` lies outside the central 95 %
   of the shifted values, and `nullMean` is the mean of the shifted values. A slowly drifting $x$
   gives a wide null distribution.

Across sessions, the photometry analysis uses a hierarchical bootstrap: animals are drawn with
replacement, then sessions with replacement within each drawn animal, 2000 times. The statistic is
the median over animals of the animal median of `rPartial`. The 95 % interval is formed by the
2.5th and 97.5th percentiles of the bootstrap values, and the p value is twice the smaller of the
fractions of bootstrap values at or below 0 and at or above 0. The same procedure is applied to
`rPartial - nullMean`.

### Example code

`examples/example_join_neural.m` fits nine simulated sessions of three animals, simulates a
per-trial neural table, joins the two, checks the alignment with the shift control, computes the
within-session partial correlations with the circular-shift null and runs the hierarchical
bootstrap. The core of the per-session computation:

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

## Worked example: fibre photometry of dopamine

Dopamine was recorded by fibre photometry in the nucleus accumbens and the dorsolateral striatum
during the task. Each trial was summarised by mean ΔF/F in fixed windows.

| epoch | window | baseline |
|---|---|---|
| `preCue` | $[-1, 0)$ s from the cue | none (relative to the session baseline) |
| `cueResp` | $[0.3, 0.4)$ s from the cue | minus `preCue` |
| `periLick` | $[-0.05, 0)$ s from the first lick | minus `preCue` |
| `postLick` | $[0.35, 0.5)$ s from the first lick | minus `preCue` |
| `postLastLick` | $[0.35, 0.5)$ s from the last lick of the lick bout | minus `preCue` |

The epochs were paired with fitted quantities by their timing. Epochs before the outcome (`preCue`,
`cueResp`, `periLick`) were compared with quantities defined before the trial: the delay estimate
and timed location of the policy models, the reward rate, the weight of the early component, the
predicted median, and the bias and prediction of a dynamic regression. Epochs after the outcome
(`postLick`, `postLastLick`) were compared with quantities computed from the outcome: the
prediction error and its magnitude, the steps of the learning rules, the surprise, the change of
the regression bias and the regression's prediction error, separately on rewarded and on unrewarded
trials. Each comparison used the within-session partial Spearman correlation with lick time and
trial number held constant and the circular-shift null described above. The regression quantities
came from a dynamic regression with a drifting bias whose settings were fitted on other sessions,
and their correlations were summarised per region and training phase by the hierarchical bootstrap
over animals and sessions. The policy-latent analysis excluded the warmup trials, ran on all trials
and separately on trials assigned to the timed and to the early component, counted a session above
the null when `rPartial` exceeded the 95th percentile of the shifted values, and also reported a
null in which the fitted quantity was permuted across trials.

## Spiking and calcium imaging

The procedure applies per neuron. For silicon-probe recordings, a trial measure is the spike count
or rate of a unit in a window aligned to the cue or to the first lick. For calcium imaging, it is
the mean ΔF/F of a cell in such a window, with a pre-cue baseline subtracted. The within-session
partial correlation and the circular-shift null are computed per neuron, in the same way as per
photometry session.

- Window placement. A window aligned to the cue can contain the first lick on trials with a short
  lick time. Windows aligned to the lick contain lick-related motor activity. Holding lick time
  constant reduces these dependences, and part of them can remain.
- Calcium indicator kinetics. Fluorescence decays over hundreds of milliseconds to seconds, so a
  window after the lick can carry activity from before it, and a pre-cue window can carry activity
  from the previous trial.
- Population summaries. Neurons are nested in sessions and animals. Resampling animals, then
  sessions, then neurons extends the hierarchical bootstrap. Compare the fraction of neurons above
  the null with the 5 % expected from the null alone.
- Multiple comparisons. Many neurons, epochs and quantities are tested. Report the number of tests
  with every summary.

The package contains no spike sorting, motion correction, cell extraction or photometry processing.
It provides the per-trial behavioural quantities and their timing.
