# Model definitions

The package fits the first lick times of the self-timed licking task with six model families. In
the task a head-fixed mouse hears a cue and licks, and the first lick after the cue is rewarded
when it comes at or after a required delay.

| family | model of the lick time of a trial | fitted to | functions |
|---|---|---|---|
| [Lick-time distributions](#lick-time-distributions) | independent draws from one distribution | one session or one delay block | `ttDistFamilies` |
| [Policy models](#policy-models) | mixture whose timed component follows the previous trial and a learning rule | one session, with a prior shared by the sessions of an animal | `ttModel`, `ttFitSession`, `ttFitAnimal` |
| [Static regressions](#static-regressions) | regression of log lick time on trial history and before-cue covariates with constant coefficients | one session, with a prior shared by the sessions of a training phase | `ttStaticRegFit` |
| [Dynamic regressions](#dynamic-regressions) | the same regression with a bias that follows a random walk within the session | one session, with settings fitted on that session or on other sessions | `ttRegFitSessions` |
| [Hierarchical regressions](#hierarchical-regressions) | the static or dynamic regression with coefficients that vary over sessions and animals | all sessions of a cohort jointly | `ttHierFit`, `ttHierDyn` |
| [Recurrent network](#recurrent-network) | mixture whose parameters are the output of a recurrent network run over the trials of the session | all sessions of a cohort, with animal folds | `python/ttgru` |

The calls are in [usage.md](usage.md) and the output columns in [outputs.md](outputs.md).

## Terms

| term | definition |
|---|---|
| cue | the sound that starts the timed part of a trial. Lick times are measured from its onset |
| required delay | the time after the cue before which a lick earns no reward, set by the experimenter for each trial (s) |
| first lick time, lick time | the time from the cue to the first lick of the trial (s). The models describe this one number per trial |
| cued trial | a trial with a cue, a first lick after the cue, and a defined required delay. The models are fitted to cued trials |
| early lick | a first lick before the required delay. The trial is not rewarded |
| rewarded trial | a trial whose first lick comes at or after the required delay |
| outcome | the result of a trial: early lick, reward, no response, or no-cue trial |
| session | one continuous run of trials of one animal, stored in one file |
| training phase | a label of a session that states its place in the training sequence of the animal: cue association, early or late delay training, fixed delay, or switching between two delays |
| delay block | the trials of a session that share one required delay, in a session with more than one required delay |
| before-cue covariate | a measurement of a trial that is complete when the cue starts, for example the number of licks before the cue. The models with covariates use it as a predictor of the lick time of the same trial |
| ITI | inter-trial interval: the time between the first lick of one trial and the cue of the next |
| log-normal distribution | the distribution of a positive quantity whose logarithm is normally distributed. It is described by its median and by the standard deviation (SD) of the logarithm |
| mixture | a distribution in which every observation comes from one of several component distributions, chosen at random with fixed probabilities called weights |
| timed component | the component of a mixture that describes licks timed relative to the cue: a log-normal distribution around the lick time that the animal currently aims for |
| early component | the component of a mixture that describes licks emitted soon after the cue at a constant rate: an exponential distribution. A lick from the early component is unrelated to the lick time that the animal aims for |
| trial history | the lick times and outcomes of the earlier trials of the session |
| lag | the number of trials back in the trial history. Lag 1 is the previous trial |
| bias | the intercept of a regression: the predicted log lick time at average trial history |
| random walk | a quantity that changes at every trial by a small random step that is independent of the earlier steps |
| Kalman filter | an algorithm that estimates a quantity that follows a random walk, at each trial, from the trials before it |
| smoother | the companion algorithm that estimates the same quantity at each trial from all trials of the session |
| prior | a distribution that states which parameter values are plausible before the data of the session are used |
| MAP fit | maximum a posteriori fit: the parameter values that maximise the product of the likelihood of the data and the prior |
| empirical Bayes | estimation of the prior from the data, here from the fits of all sessions of one animal |
| fixed effect | in a hierarchical regression, a coefficient shared by all sessions that states how a label of the session, such as its training phase, changes the model |
| random effect | in a hierarchical regression, the deviation of one animal or one session from the value given by the fixed effects, treated as a draw from a normal distribution with an estimated SD |
| posterior SD | the SD of the uncertainty about a parameter after the fit. An interval of ± 1.96 posterior SD around the estimate is an approximate 95 % interval |
| log density | the natural logarithm of the density that a model assigns to the observed lick time, averaged over trials. The density is per second, so the unit is log(1/s), and the average is counted in nats per trial. A model that is 0.1 nats per trial above another assigns, per trial, a density that is higher by the factor $e^{0.1} = 1.11$ in the geometric mean over trials |
| within-session correlation | the Pearson correlation, over the trials of one session, between the lick time that a model predicts and the observed lick time |
| median absolute error | the median over trials of the absolute difference between predicted and observed lick time (s) |
| held-out trials | trials that did not enter the fit of the parameters with which they are predicted |
| shuffle control | the same fit applied to a copy of the session in which the trials, the before-cue covariates, or both are in random order. Its score is the score that a model reaches without a relation of the lick time to the trial order or to the covariates |
| learning rule | the rule by which a policy model changes its policy after the outcome of a trial |
| reward prediction error | the reward of a trial minus the reward rate that the animal expects, here a running average of the earlier rewards. It scales the update of the policy-gradient actor |
| RL | reinforcement learning. The policy models are RL models of the lick time |
| GRU | gated recurrent unit, the recurrent layer of the network in `python/ttgru` |

## Notation and conventions

### Symbols

| symbol | meaning | unit |
|---|---|---|
| $t$ | index of a fitted trial within its session, in trial order | |
| $n$ | number of fitted trials of the session | |
| $\tau_t$ | lick time of trial $t$ | s |
| $y_t$ | $\log \tau_t$ | log s |
| $d_t$ | required delay of trial $t$ | s |
| $r_t$ | reward, 1 when $\tau_t \ge d_t$ and 0 otherwise | |
| $\tilde r_t$ | reward coded $2 r_t - 1$: 1 for a rewarded trial and $-1$ otherwise | |
| $c_t$ | vector of the transformed before-cue covariates of trial $t$ | log units |
| $\mathrm{LN}(\tau; m, s)$ | log-normal density with log median $m$ and SD $s$ of $\log \tau$ | 1/s |

$$\mathrm{LN}(\tau; m, s) = \frac{1}{\tau s \sqrt{2\pi}} \exp\left(-\frac{(\log \tau - m)^2}{2 s^2}\right)$$

Logarithms are natural. The policy models code the reward as $r_t$ (0 or 1), and the regressions
code it as $\tilde r_t$ (1 or $-1$).

### Fitted trials

The **fitted trials** of a session are its cued trials that remain after the option `'dropFirst'`
has removed trials from the start of the session. Every model works on the fitted trials in order,
so the previous trial of a model is the previous fitted trial. Trials without a lick, no-cue trials,
and removed trials enter neither the trial history nor the learning updates.

### Model inputs

The inputs of a model for trial $t$ are the trial history and, for a model with covariates, the
before-cue covariates of trial $t$. The required delay $d_t$ is not an input of any model in the
default lists of the wrappers. The required delay determines the outcome of the trial, and the
models receive the outcome. The required delay is read in three places outside the model inputs:
the lick-time distribution is fitted separately to the trials of each delay block, the options
`'block'` and `'mix', "hist"` of `ttRegModel` use an indicator of the delay block, and the training
phase of a session is assigned from its required delays.

### Before-cue covariates

`ttLoadSession` computes ten before-cue covariates from the events of a Bpod session file and
stores them in the trial table in columns named `preCue_<name>`. The cue onset of a trial is the
first entry into the sample state, licks are the lick-port events, and times are on the Bpod
session clock.

| column | definition | unit | transform |
|---|---|---|---|
| `preCue_tSession` | cue onset minus the start of the first trial of the session | s | log of the value |
| `preCue_cueInterval` | cue onset minus the cue onset of the previous trial with a cue onset | s | log of the value |
| `preCue_nLicks` | licks of the trial before its cue onset | count | log of 1 + value |
| `preCue_stopLickPeriod` | time from the first entry into the no-lick state before the cue to the end of its last visit. A lick during the state restarts its timer | s | log of the value |
| `preCue_stopLickTimer` | duration of the last visit of the no-lick state: the no-lick timer drawn for the trial | s | log of the value |
| `preCue_sinceLastLick` | cue onset minus the last lick before it, in this or an earlier trial | s | log of the value |
| `preCue_preSample` | duration of the pre-sample state | s | log of the value |
| `preCue_itiLicks` | licks in the ITI: from the first lick after the previous cue onset to the cue onset, that first lick excluded. The interval starts at the previous cue onset when the previous trial had no lick | count | log of 1 + value |
| `preCue_itiDuration` | duration of that interval | s | log of the value |
| `preCue_itiLickRate` | `preCue_itiLicks` divided by `preCue_itiDuration` | 1/s | log of 1 + value |

Bpod records no events between the end of a trial and the start of the next, so licks in these gaps
are absent from the counts. The required delay of a trial enters none of the covariates.

`ttCovariateNames` defines named sets of columns.

| set | columns |
|---|---|
| `"all"` | the ten columns |
| `"preCue"` | the ten columns without `preCue_preSample` (nine columns) |
| `"preCue7"` | `preCue_stopLickPeriod`, `preCue_stopLickTimer`, `preCue_sinceLastLick`, `preCue_itiDuration`, `preCue_cueInterval`, `preCue_nLicks`, `preCue_itiLicks` |
| `"none"` | no column |

The policy models and the static and dynamic regressions apply the transform of the first table
(`ttCovariateMatrix`). A duration at or below 0 is undefined. The transformed column is centred on
its mean over the trials of the session that enter the fit, and undefined values are set to 0, the
session mean. A coefficient on a transformed column is in log s per log unit of the covariate. A
coefficient of 0.1 on a duration multiplies the predicted lick time by $2^{0.1} = 1.07$ when the
duration doubles.

The hierarchical regressions and the recurrent network apply the transform
$\mathrm{sign}(a) \log(1 + \lvert a \rvert)$ of the raw value $a$, clipped to $[-12, 12]$, to
every column. The hierarchical regressions then centre and scale each column with the mean and SD
of its training phase.

### Scores

A score compares the lick times of a set of scored trials of one session with the distributions
that a model assigns to them. For trial $t$ a model gives a density $p_t(\tau)$ of the lick time
and the median $m_t$ of that density, the **predicted median**. With $N$ scored trials:

| score | names in the outputs | definition | unit |
|---|---|---|---|
| log density | `lpd30`, `lpdAll`, `llPerTrial` | $\frac{1}{N} \sum_t \log p_t(\tau_t)$ | log(1/s), nats per trial |
| within-session correlation | `r30`, `rLog30`, `rLogAll` | Pearson correlation over the scored trials of the session of $m_t$ with $\tau_t$ (`r`), and of $\log m_t$ with $\log \tau_t$ (`rLog`) | |
| median absolute error | `mae30`, `maeAll` | median of $\lvert \tau_t - m_t \rvert$ | s |

The log density uses the whole distribution of the model and is larger when the model assigns more
probability to the observed lick times. The within-session correlation and the median absolute
error use the predicted median alone. The within-session correlation is `NaN` with five or fewer
scored trials and for a model whose predicted median is the same on every trial, such as the
lick-time distribution and the static policy.

The wrappers `ttFitSessionAll`, `ttFitAnimalAll`, and `ttFitDatasetAll` compute the scores in one of
four modes (option `'scoring'`). The **whole-session fit** is the fit of a model to all fitted
trials of the session. The per-trial columns, the parameters, and the log-likelihood columns of the
outputs come from the whole-session fit in every mode.

**Split** (`"split"`, default). Every model is fitted a second time on the first 70 % of the
fitted trials and scored on the last 30 %, which are held-out trials. With $n$ fitted trials, the
fitting trials are the first $\max(23, \mathrm{round}(0.7 n))$, and the scored trials are the
fitted trials after the first $\mathrm{round}(0.7 n)$ that are no fitting trials. The prediction of
a scored trial uses the parameters of this second fit and the state of the model run forward
through the earlier trials with their observed lick times and outcomes. The split scores measure
how well a model predicts later trials of the same session that did not enter its fit. In a session
where the lick time drifts, a model without a drifting term has a low log density on the last
30 %, because its distribution is fitted to the lick times of the first 70 %.

| family | fit on the first 70 % |
|---|---|
| lick-time distribution | family fitted to the fitting trials |
| policy models | one MAP fit under the same prior with the log-likelihood summed over the fitting trials, started at the parameters of the whole-session fit and then at the starts of `ttFitSession` |
| static regressions | `ttStaticRegFit` with `'fitRows'`, `"first70"` |
| dynamic regressions | settings fitted on the fitting trials (`ttRegFitSessions` with `'fitTrials'`, `"first70"`), filter run through all trials |

Covariates and regressors are centred on means over the fitting trials. In `ttFitAnimalAll` the
quantities shared across sessions follow the same rule: the prior of the static regressions and
the settings of the dynamic regressions use the fitting trials of the sessions that supply them.
The empirical-Bayes prior of the policy models is taken from the whole-session fits. It is the one
shared quantity that uses the scored trials of the sessions of the animal.

**Shuffle control** (`"shuffle"`). Every model is also fitted to shuffled copies of the session
(`'nShuffle'` copies, default 1), by the procedure applied to the session. The scores of the
whole-session fit on all fitted trials are reported for the session (`maeAll`, `rLogAll`, `lpdAll`)
and for the copies (the same names with the suffix `_sh`, mean over the copies). A shuffled copy
keeps the distributions of lick time, outcome, and before-cue covariates over the fitted trials and
removes a relation between them (option `'shuffle'`).

| `'shuffle'` | permutation | relation removed |
|---|---|---|
| `"all"` (default) | the trials are permuted, with lick time, outcome, and required delay of a trial kept together, and the covariate rows are permuted by a second, independent permutation | of a lick time to the trial history and to the before-cue covariates of its own trial |
| `"order"` | the trials are permuted together with their covariates | of a lick time to the trial history |
| `"covariates"` | the covariate rows alone are permuted | of a lick time to the before-cue covariates of its own trial |

The score of the shuffled copies is the score that a model reaches on data without the relation.
The difference between the score of the session and the score of the shuffled copies is the part
of the score that depends on the trial order, on the before-cue covariates, or on both. Both
scores are computed on trials that entered the fit.

A permutation of the trial order also removes slow drift of the lick time within the session.
After the permutation the first and the last trials of a copy have the same distribution of lick
times. For a model without a drifting term (the lick-time distribution, the static policy, the
static regressions) the log density of a shuffled copy can therefore exceed the log density of the
session. The within-session correlation is the score to compare with the shuffle control.

**Both** (`"both"`). The split scores are computed for the session and for shuffled copies, each
copy fitted on its first 70 % and scored on its last 30 %.

**None** (`"none"`). No second fit is run. The scores of the whole-session fit are computed on the
last 30 % of its own fitted trials.

| columns | mode | scored trials | scored trials are held out |
|---|---|---|---|
| `logLik`, `llPerTrial`, `BIC` | every mode | all fitted trials | no |
| `maeAll`, `rLogAll`, `lpdAll` | every mode | all fitted trials | no |
| `mae30`, `r30`, `rLog30`, `lpd30` | `"split"`, `"both"` | last 30 % of the fitted trials | yes (`heldOut` true) |
| `mae30`, `r30`, `rLog30`, `lpd30` | `"none"`, `"shuffle"` | last 30 % of the fitted trials | no (`heldOut` false) |

In a whole-session fit the dynamic regressions predict every trial from the earlier trials, with
settings fitted on the whole session. The lick-time distribution, the policy models, and the static
regressions score trials whose lick times entered their parameters.

Scores of the other functions:

| function | score | scored trials are held out |
|---|---|---|
| `ttRegFitSessions`, `ttStaticRegFit` | `ll`, `mae`, `rLog` on design rows 21 to $n$, and `ll30`, `mae30`, `rLog30` on the last 30 %. `rLog` is the correlation of the log predicted median with the log lick time | no for the default options. Yes for `ll30`, `mae30`, `rLog30` with `'fitTrials'`, `"first70"` or `'fitRows'`, `"first70"` |
| `ttHierFit`, `ttHierDyn` | `llFit`: log density of the lick time over the rows that entered the fit. `llHeldOut`: the same over the rows left out by `'fitRows'` | `llFit` no, `llHeldOut` yes |
| `ttHeldOut` | scores of the policy models on the last 30 % of each session from a fit on the first 70 % | yes |
| `python/ttgru` | `llPerTrial`, `rLogWithin`, `mae` of every scored trial | yes: every trial is predicted by networks trained without its animal |

## Lick-time distributions

### Description

A lick-time distribution assumes that the animal behaves in the same way on every trial of the
session: each lick time is an independent draw from one distribution, and earlier trials have no
effect. The default family, log-normal + exponential (`ln_exp`), is a mixture of a timed component
and an early component. On most trials the animal waits for a time that it aims for, and these
lick times scatter around a median with a spread that is proportional to the median. On the
remaining trials the lick comes from the early component, at a constant rate from the cue onward.

The fit has four parameters. The median of the timed component is the lick time that the animal
aims for (s). The width of the timed component is the variability of its timing on a logarithmic
scale: a width of 0.3 means that about two thirds of the timed licks fall within a factor
$e^{0.3} = 1.35$ of the median. The weight of the early component is the fraction of trials whose
lick comes from the early component. The rate of the early component states how soon after the cue
these licks come: their mean lick time is one over the rate.

The output per trial is the probability that the lick of the trial came from the early component
given its lick time, and the log density of the lick time.

### Log-normal + exponential

$$p(\tau) = (1 - w)\,\mathrm{LN}(\tau; \mu, s) + w\,\lambda e^{-\lambda \tau}$$

$$q_{\mathrm{early}}(\tau) = \frac{w \lambda e^{-\lambda \tau}}{p(\tau)}$$

$q_{\mathrm{early}}(\tau_t)$ is the probability that the lick of trial $t$ came from the early
component, given its lick time.

| symbol | name in code | meaning | unit | bounds |
|---|---|---|---|---|
| $e^{\mu}$ | `median_s` | median of the timed component | s | positive |
| $s$ | `width_log` | SD of log lick time in the timed component | log s | positive |
| $\lambda$ | `rate_per_s` | rate of the early component | 1/s | positive |
| $w$ | `weight_exp` | weight of the early component | | $(0, 1)$ |

The optimiser works on the unconstrained vector `theta` $= (\mu, \log s, \log \lambda,
\mathrm{logit}\, w)$. No prior is used.

### Fitting procedure

The fit maximises the log-likelihood $\sum_t \log p(\tau_t)$ with `fminunc` (quasi-Newton, at most
2000 iterations and 4000 function evaluations, optimality tolerance $10^{-7}$, step tolerance
$10^{-9}$) from three starts and keeps the start with the largest likelihood. The three starts pair
three log-normal starts (mean and SD of $\log \tau$, the log median of the upper half of the lick
times with $s = 0.3$, and the mean of $\log \tau$ plus 0.2 with 0.7 times its SD) with the rates
$1/\bar\tau$, $0.5/\bar\tau$ and $2/\bar\tau$ and the weights 0.05, 0.2 and 0.4, where $\bar\tau$ is
the mean lick time. The median of the fitted mixture (`predMedian`) is found by bisection on its
distribution function.

### Fit within the session wrappers

`ttFitSessionAll` and `ttFitAnimalAll` fit the family named by `'distFamily'` (default `'ln_exp'`)
to the fitted trials of each session (unit `"session"`). When the session has more than one
required delay, the family is also fitted to every delay block. Delay levels are the required
delays rounded to 0.05 s, and a level with at least `'minBlock'` trials (default 80) is a delay
block, with a unit name of the form `"delay 1.00 s"`. Per trial, the wrappers report the
probability of the early component under the session fit (`dist_pEarly`) and under the fit of the
delay block of the trial (`dist_pEarlyBlock`), the log density of the lick time under the session
fit (`dist_logLik`) and the distribution function of the session fit at the lick time (`dist_pit`).
For the families `lnmix2` and `lnmix3` the early component is the log-normal with the smaller
median. Other families return `NaN` for the two probabilities. The parameters are fitted to all
trials of the unit, so the per-trial values of a trial depend on the lick times of the whole
session.

### Other families

`ttDistFamilies` defines ten families with positive support. Parameters are kept on an
unconstrained scale: locations in log s, scales and rates as logarithms, weights as logits.

| name | density | parameters | fit |
|---|---|---|---|
| `invgauss` | inverse Gaussian | 2 | closed-form maximum likelihood |
| `lognormal` | log-normal | 2 | mean and SD of $\log \tau$ |
| `gamma` | gamma | 2 | `gamfit` |
| `weibull` | Weibull | 2 | `wblfit` |
| `ig_unif` | inverse Gaussian + uniform on $(0, T]$ | 3 | `fminunc`, 3 starts |
| `ln_unif` | log-normal + uniform on $(0, T]$ | 3 | `fminunc`, 3 starts |
| `ln_exp` | log-normal + exponential | 4 | `fminunc`, 3 starts |
| `ln_race` | first of a log-normal process and a constant-rate process with rate $h$: $f_{LN}(\tau) e^{-h\tau} + h e^{-h\tau} (1 - F_{LN}(\tau))$ | 3 | `fminunc`, 3 starts |
| `lnmix2` | two log-normals | 5 | expectation-maximisation on $\log \tau$ (`fitgmdist`, 3 replicates), then `fminunc` |
| `lnmix3` | three log-normals | 8 | as `lnmix2` |

$T$ is 1.001 times the largest lick time of the trials that the family is fitted to.

### Comparison of families

`ttDistCV(D, outDir)` fits each family to every session with at least `'minTrials'` (80) cued
trials and to every delay block with at least `'minBlock'` (80) trials, under three schemes: `full`
(all trials, log-likelihood per trial and Bayesian information criterion, BIC), `random5` (5-fold
random split) and `forward` (first 70 % of the trials fitted, last 30 % scored). The scores on the
held-out trials are the mean log-likelihood per trial (`testLL`), the Kolmogorov-Smirnov distance
between the held-out lick times and the fitted distribution function (`testKS`), the fraction of
held-out lick times inside the 10-90 % predictive interval (`cover80`) and the median absolute
error of the predicted median (`medAE`, s). `ttDistSummary` tabulates the scores relative to a
reference family by training phase and writes the fitted component quantities per unit.
`ttDistGOF` compares the fit of one family on half of a session with the agreement between two
random halves of the same session. `ttDistNoCue` compares licking on no-cue trials with the fitted
early component.

## Policy models

### Description

A policy model assumes that the animal aims for a lick time and adjusts it from trial to trial. On
each trial the lick time is a draw from a mixture, the **policy**. The timed component of the
policy is a log-normal distribution around the lick time that the animal aims for on that trial.
The early component accounts for licks emitted soon after the cue. The median of the timed
component can depend on the lick time and outcome of the previous trial (history terms), on the
before-cue covariates of the trial, and on a learning rule that moves it after every outcome. The
policy models are reinforcement-learning (RL) models, and they differ in the learning rule.

- The static policy is the same on every trial of the session.
- In the history policy, the median of the timed component follows the previous lick time and the
  previous reward through constant weights.
- In the policy-gradient actor, the median of the timed component moves after every trial in the
  direction that makes the lick of that trial more probable, scaled by the reward prediction error
  (reward minus the running reward rate). A reward above the expected rate pulls the median towards
  the lick that earned it. A trial without reward pushes the median away from the lick.
- The actor with a critic is the policy-gradient actor with a learned value in place of the running
  reward rate. A critic updates the value after every trial with its own learning rate, and the
  reward prediction error is the reward minus the expected reward given by the critic.
- In the step-shaped action value model, the animal holds an action value $Q(\tau)$, the reward
  expected for a lick at time $\tau$, which rises from 0 to 1 around its estimate of the required
  delay. The reward prediction error is the reward minus $Q$ at the lick time of the trial, and it
  moves the estimate after every trial. A lick well before the estimate that earns no reward gives
  an error near 0, and a lick near the estimate gives a large error of either sign.
- In the unsigned-error actor, the median moves in the same direction, scaled by the size of the
  reward prediction error, so every surprising outcome pulls the median towards the lick.
- In the threshold-tracking actor, the animal keeps an estimate of the required delay, and the
  median of the timed component follows it. The estimate moves only when an outcome contradicts it.
  A reward for a lick earlier than the estimate lowers the estimate towards that lick. An early lick
  later than the estimate raises the estimate towards that lick. All other outcomes leave it
  unchanged.

The fitted parameters describe the behaviour of the session. The starting intercept is the log of
the lick time that the animal aims for at the start of the session. The history weights state how
far that lick time shifts with the previous lick time and with the previous reward. A learning
rate states how far the lick time aimed for moves after one outcome: with a learning rate of 0.1
the threshold-tracking actor moves its estimate by one tenth of the distance to the lick. The
width is the variability of the timed licks on a logarithmic scale. The weight and the rate of the
early component state how often and how soon after the cue the licks of the early component come.
A coefficient of a before-cue covariate states how the lick time aimed for changes with that
covariate.

The output per trial is the median of the timed component before the trial, the estimate of the
required delay (threshold-tracking actor), the weight of the early component, the predicted
median, the probability that the lick came from the early component, the log density of the lick
time, and the reward prediction error and the move of the median after the trial.

### Prediction errors on single trials

Three policy models compute a signed reward prediction error on every trial: the policy-gradient
actor, the actor with a critic, and the step-shaped action value. The threshold-tracking actor
changes its estimate on the trials whose outcome contradicts it and has no error on the other
trials. For each model the wrappers return two per-trial columns.

| column | content |
|---|---|
| `rl_<label>_value` | expected reward before the outcome of the trial |
| `rl_<label>_rpe` | reward prediction error of the trial |

| model | `ttModel` arguments after `'family','lnexp','timed','historyLearn','early','fixed'` | expected reward | learning rates |
|---|---|---|---|
| policy-gradient actor | `'signal','rate','rule','pg'` | running average of the earlier rewards, with the fixed step $\beta = 0.02$ | `alpha_z` |
| actor with a critic | `'signal','td','rule','pg'` | value $V$ of the critic | `alpha_z`, `alpha_v` |
| step-shaped action value | `'rule','stepq'` | $Q(\tau_t)$, the value of the lick time of the trial | `alpha_z` |

The steps for one session:

```matlab
base   = {'family', 'lnexp', 'timed', 'historyLearn', 'early', 'fixed'};
models = {[base, {'signal', 'rate', 'rule', 'pg'}], [base, {'signal', 'td', 'rule', 'pg'}], [base, {'rule', 'stepq'}]};
labels = ["rewardRate", "critic", "stepValue"];
R = ttFitSessionAll(file, 'models', "rl", 'policyModels', models, 'policyLabels', labels, 'staticModels', "mix", 'outDir', outDir);
R.fits(R.fits.unit == "session", {'branch', 'label', 'lpd30', 'rLog30'})                               % scores next to the static regression
R.params(R.params.branch == "rl" & startsWith(R.params.param, "alpha"), {'label', 'param', 'value', 'sd'})   % learning rates
t = R.trials(R.trials.fitted, {'session', 'bpodTrial', 'lickTime', 'rewarded', 'rl_rewardRate_rpe', 'rl_rewardRate_value'});
```

1. Fit the session with the models above and with the static regression `mix` as the reference.
2. Compare the held-out scores `lpd30` and `rLog30` of each model with those of the static
   regression. A model at or above the regression describes the lick times as well as the
   regression does.
3. Read the learning rates with their SD from `R.params`. A learning rate of 0 with SD `NaN` is at
   its lower bound, which means that the timed lick time does not follow the error in that
   session. The error of the policy-gradient actor is still defined then, because its baseline has
   a fixed step.
4. Take the columns `rl_<label>_rpe` and `rl_<label>_value` from `R.trials` and join them with a
   per-trial table of another signal on `session` and `bpodTrial`.
5. Relate the error to the signal within rewarded and within unrewarded trials, because the error
   and most signals both follow the reward itself. Hold the lick time and the trial number
   constant, and compare with a null distribution from circular shifts of the error.

`examples/example_rpe_session.m` runs these steps on the recorded example session, draws the
errors by trial and by lick time, and relates them to a stand-in signal on single trials and in
bins of the error. The lines to change for a new session are marked `CHANGE` in the script. The
exact definitions of the two columns are in [Learning signal](#learning-signal).

### Policy families

`ttPolicy` evaluates three families. Every quantity of the policy is a **channel** with an
unconstrained value $u_c(t)$.

| family | $p(\tau_t)$ | channels |
|---|---|---|
| `ln` | $\mathrm{LN}(\tau; z, \sigma)$ | $z$ |
| `lnexp` | $(1 - \pi)\,\mathrm{LN}(\tau; z, \sigma) + \pi\,\rho_E e^{-\rho_E \tau}$ | $z$, $\log \rho_E$, $\ell$ |
| `lnmix2` | $(1 - \pi)\,\mathrm{LN}(\tau; z, \sigma) + \pi\,\mathrm{LN}(\tau; z_1, s_1)$ | $z$, $z_1$, $\ell$ |

$z$ is the log median of the timed component, $\rho_E$ the rate of the early component (1/s),
$z_1$ and $s_1$ the log median and width of the early log-normal, and $\pi = 1/(1 + e^{-\ell})$ the
weight of the early component. The width $\sigma$ is a constant of the session unless the option
`'width'` says otherwise. The posterior probability of the early component given the lick is
$\mathrm{resp}_t = \pi f_E(\tau_t) / p(\tau_t)$, with $f_E$ the density of the early component. The
gradient of the log density with respect to a channel, $g_c(t) = \partial \log p(\tau_t) / \partial
u_c$, is for `lnexp`

$$g_z = (1 - \mathrm{resp})\frac{\log\tau - z}{\sigma^2}, \qquad g_{\log\rho_E} = \mathrm{resp}\,(1 - \rho_E \tau), \qquad g_\ell = \mathrm{resp} - \pi$$

### Trial-to-trial dependence of a channel

With one lag (`'nLags'`, 1) the history regressors of trial $t$ are
$h_t = (\log \tau_{t-1}, r_{t-1})$ and $x_t = (1, h_t)$. With two lags
$x_t = (1, \log\tau_{t-1}, \log\tau_{t-2}, r_{t-1}, r_{t-2})$. The options `'timed'` (channel $z$)
and `'early'` (the other channels) select one mode per group of channels.

| mode | $u_c(t)$ | updated after trial $t$ |
|---|---|---|
| `fixed` | $b_c$ | nothing |
| `history` | $b_c + w_c^\top h_t$ | nothing |
| `learn` | $b_c(t)$ | the intercept $b_c$, by the learning rule |
| `historyLearn` | $W_c(t)^\top x_t$ | all of $W_c$ (policy gradient) or the intercept (other rules) |

The weights start at the fitted values $W_c(1) = (b_c, w_c)$. During the first `'warmup'` trials
(default 10) the regressors are $x_t = (1, 0, \dots, 0)$ and no channel is updated. The reward rate
$\bar r_t$ is updated from the first trial.

### Before-cue terms

The option `'covariates'` adds a linear term of the before-cue covariates to the timed location,

$$u_z(t) = W_z(t)^\top x_t + c_t^\top b$$

with $c_t$ the transformed and centred covariates of trial $t$ and one constant coefficient per
covariate. The value of the option is a set name of `ttCovariateNames` or a list of column names.
The term enters from the first trial, including the warmup trials. The learning rules act on the
intercept and do not receive the term: the threshold rule compares $\log \tau_t$ with
$B_t = b_z(t) - m$. The coefficient of column `preCue_<name>` is the parameter `b_<name>`.

### Learning signal

| `'signal'` | $\delta_t$ | state |
|---|---|---|
| `rate` (default) | $r_t - \bar r_t$ | $\bar r_t = (1 - \beta)\,\bar r_{t-1} + \beta r_t$, $\bar r_0 = 0$, $\beta = 0.02$ |
| `unsigned` | $\lvert r_t - \bar r_t \rvert$ | as `rate` |
| `td` | $r_t - \bar r_t + \gamma V - V$ | $V \leftarrow V + \alpha_v \delta_t$ |
| `q` | $r_t - Q(\tau_t)$ | $Q(\tau) = v^\top (1, \log\tau, \log^2\tau)$, $v \leftarrow v + \alpha_q \delta_t (1, \log\tau_t, \log^2\tau_t)$ |
| `raw` | $r_t$ | |

The reward rate $\bar r_t$ includes the reward of trial $t$, so for `rate`
$\delta_t = (1 - \beta)(r_t - \bar r_{t-1})$. The output column `rl_<label>_rho` holds
$\bar r_{t-1}$, the rate before the trial.

The update of $Q$ for the signal `q` has no normalisation. It diverges when
$\alpha_q \lVert (1, \log\tau_t, \log^2\tau_t) \rVert^2$ exceeds 2, which occurs for lick times far
from 1 s.

The output columns `rl_<label>_value` and `rl_<label>_rpe` hold the expected reward before the
outcome and the signed prediction error that drives the update of the timed location.

| model | `value` | `rpe` |
|---|---|---|
| `'signal'` `rate` or `unsigned`, rule `pg` | $\bar r_{t-1}$ | $r_t - \bar r_t = (1 - \beta)(r_t - \bar r_{t-1})$ |
| `'signal'` `td`, rule `pg` | $V$ before its update | $\delta_t$ |
| `'signal'` `q`, rule `pg` | $Q(\tau_t)$ before its update | $\delta_t$ |
| rule `stepq` | $Q(\tau_t)$ with the estimate before its update | $r_t - Q(\tau_t)$ |
| rules `threshold` and `bayes`, signal `raw`, timed modes `fixed` and `history` | `NaN` | `NaN` |

The values are computed on every trial, including the warmup trials. $\bar r_0 = 0$ and $V = 0$
at the first trial, so the expected reward of the first trials of a session is below the reward
rate of the animal.

### Learning rules for the timed location

| `'rule'` | update after trial $t$ | parameters |
|---|---|---|
| `pg` (policy gradient) | $\Delta_t = \alpha_z \delta_t g_z(t)$. With `historyLearn` $W_z \leftarrow W_z + \Delta_t x_t$, with `learn` $b_z \leftarrow b_z + \Delta_t$ | `alpha_z` |
| `pg` with `'signal'`, `'unsigned'` (unsigned error) | the same with $\delta_t = \lvert r_t - \bar r_t \rvert$ | `alpha_z` |
| `threshold` (threshold tracking) | $B_t = b_z - m$. If $r_t = 1$ and $\log\tau_t < B_t$, $\Delta_t = \alpha_{\mathrm{down}}(\log\tau_t - B_t)$. If $r_t = 0$ and $\log\tau_t > B_t$, $\Delta_t = \alpha_{\mathrm{up}}(\log\tau_t - B_t)$. Otherwise $\Delta_t = 0$. Then $b_z \leftarrow b_z + \Delta_t$ | `alpha_up`, `alpha_down`, `m_z` |
| `stepq` | $Q(\tau) = \mathrm{logistic}((\log\tau - B)/\kappa)$, $\kappa = 0.15$, $B = b_z - m$, $b_z \leftarrow b_z + \alpha_z (r_t - Q(\tau_t))\,\partial Q / \partial B$ | `alpha_z`, `m_z` |
| `bayes` | log posterior over $B$ on 120 grid points in $[\log 0.03, \log 8]$, updated as $\lambda_b \log \mathrm{post} + \log L$ with $L = \epsilon_b + (1 - 2\epsilon_b)[B \le \log\tau_t]$ when rewarded and $\epsilon_b + (1 - 2\epsilon_b)[B > \log\tau_t]$ when not. The intercept is replaced by the posterior mean plus $m$ | `lambda_b`, `eps_b`, `m_z` |
| `shift` | $b_z \leftarrow b_z - \alpha_z \delta_t$, $\alpha_z \in [-1, 1]$ | `alpha_z` |
| `qmax` | $b_z \leftarrow b_z + \alpha_z(\arg\max_{\log\tau} Q - b_z)$, requires `'signal'`, `'q'` | `alpha_z` |

The policy-gradient rule is REINFORCE with a reward-rate baseline (Williams, 1992). The
unsigned-error rule weights the same gradient by the magnitude of the prediction error, as the
associability of Pearce and Hall (1980) weights learning by recent surprise.

The threshold rule has one learning rate by default (`'tieRates'`, true): $\alpha_{\mathrm{down}} =
\alpha_{\mathrm{up}}$, named `alpha_up`. With `'tieRates'`, false the two rates are separate
parameters. `alpha_up` scales the upward move of the estimate after an unrewarded lick later than
the estimate, and `alpha_down` scales the downward move after a rewarded lick earlier than the
estimate. The margin $m$ is the parameter `m_z` with `'margin'`, true and 0 otherwise.

When the early channels are in a learning mode they follow the policy gradient with the same
signal, $b_c \leftarrow b_c + \alpha_{\mathrm{early}}\,\delta_t\,g_c(t)$, or
$W_c \leftarrow W_c + \alpha_{\mathrm{early}}\,\delta_t\,g_c(t)\,x_t$ with `historyLearn`. One
learning rate, `alpha_early`, is shared by $\log\rho_E$ and $\ell$ (`'earlyShareAlpha'`, default
true).

### Optional terms

| option | effect | parameters |
|---|---|---|
| `'covariates'` | before-cue terms on the timed location | `b_<name>` |
| `'tieRates'`, false | separate upward and downward learning rates of the threshold rule | `alpha_up`, `alpha_down` |
| `'margin'`, true | free offset $m$ between the timed location and the estimate of the required delay | `m_z` |
| `'wRule'`, `'pg'` or `'unsigned'` | the history weights of $z$ learn: $w_z \leftarrow w_z + \alpha_w \delta_t g_z(t) h_t$, with $\lvert\delta_t\rvert$ for `'unsigned'` | `alpha_w` |
| `'interaction'`, true | adds $w_{z,\tau R} \log\tau_{t-1} r_{t-1}$ to $z$ | `w_z_tauR` |
| `'width'`, `'history'` | $\log\sigma_t = \log\sigma + w_{\sigma}^\top h_t$ | `w_lsig_tau<k>`, `w_lsig_R<k>` |
| `'state'`, true | post-reward state $s_t = \lambda_s s_{t-1} + r_{t-1}$ added to $z$ with weight $c_{sz}$ and to $\ell$ with weight $c_{s\pi}$ | `lambda_s`, `c_sz`, `c_spi` |
| `'width'`, `'state'` (with `'state'`) | $\sigma_t = \sigma e^{c_{s\sigma} s_t}$ | `c_ssig` |
| `'nLags'`, 2 | two lags in $h_t$ | `w_<c>_tau2`, `w_<c>_R2` |

### Model names

`ttModel` returns `model.shortName`, built from the options:

    <family>_T<timed>_E<early>[_S<signal>][_R<rule>][_tworates][_margin][_W<wRule>][_int][_sig<width>][_state][_lag2][_cov<K>]

`_S<signal>` appears when the signal is other than `rate`, `_R<rule>` when the rule is other than
`pg`, `_tworates` when `'tieRates'` is false, `_sig<width>` when `'width'` is other than `fixed`,
and `_cov<K>` for a model with $K$ covariate terms. The family `ln` has no early component, and its
names start with `ln_T<timed>`.

| label in the wrappers | `ttModel` arguments | parameters |
|---|---|---|
| `static` | `'family','lnexp','timed','fixed','early','fixed'` | `b_z`, `b_logr`, `b_ell`, `sigma` |
| `policyGradient` | `'family','lnexp','timed','historyLearn','early','fixed','signal','rate','rule','pg'` | `b_z`, `w_z_tau1`, `w_z_R1`, `alpha_z`, `b_logr`, `b_ell`, `sigma` |
| `threshold` | `'family','lnexp','timed','historyLearn','early','historyLearn','rule','threshold'` | `b_z`, `w_z_tau1`, `w_z_R1`, `alpha_up`, `b_logr`, `w_logr_tau1`, `w_logr_R1`, `alpha_early`, `b_ell`, `w_ell_tau1`, `w_ell_R1`, `sigma` |
| `thresholdPreCue` | the arguments of `threshold` with `'covariates', "preCue7"` | the parameters of `threshold` and one `b_<name>` per available covariate |

These four are the policy models of the preset `"all"` of the wrappers. `ttModelSet` returns named
lists of argument lists.

| set | models |
|---|---|
| `'core'` | family `lnexp` with a fixed early component: static policy, history policy, policy-gradient actor, unsigned-error actor, and threshold-tracking actor, the three actors with history terms |
| `'families'` | the core set for each of the families `ln`, `lnexp`, and `lnmix2` |
| `'early'` | the three actors with an early component that also learns |
| `'signals'` | grid of learning signals and rules on the timed location without history terms |
| `'extended'` | the core set and variants with the post-reward state, the margin, two learning rates, and two lags |
| `'covariates'` | threshold-tracking actor with a learning early component: one rate and two rates, each without and with the before-cue terms of `"preCue7"` |

### Parameters

Bounds are those of `ttModel`. The prior mean and precision are the defaults of `ttPrior`, which
also start the empirical-Bayes procedure. The prior of a parameter is normal with the given mean
and precision (inverse variance).

| name in code | meaning | unit | bounds | prior mean | prior precision |
|---|---|---|---|---|---|
| `b_z` | starting intercept of the timed location: log median of the timed component at zero history | log s | $[\log 0.03, \log 8]$ | $\log 0.7$ | 0.5 |
| `w_z_tau1` | weight of the previous log lick time on $z$ | log s per log s | $[-2, 2]$ | 0 | 2 |
| `w_z_R1` | weight of the previous reward on $z$ | log s | $[-3, 3]$ | 0 | 2 |
| `alpha_z` | learning rate of the timed location (`pg`, `stepq`, `shift`, `qmax`) | | $[0, 1]$ | 0.01 | 10 |
| `alpha_up` | learning rate of the threshold rule for upward moves (for both directions with `'tieRates'`, true) | | $[0, 1]$ | 0.05 | 5 |
| `alpha_down` | learning rate of the threshold rule for downward moves (`'tieRates'`, false) | | $[0, 1]$ | 0.05 | 5 |
| `m_z` | margin between the timed location and the estimate of the required delay | log s | $[-1, 1.5]$ | 0.2 | 1 |
| `b_<name>` | coefficient of the before-cue covariate `preCue_<name>` on the timed location | log s per log unit | $[-2, 2]$ | 0 | 1 |
| `b_logr` | log rate of the early component | log(1/s) | $[\log 0.02, \log 50]$ | 0 | 0.5 |
| `b_ell` | logit of the weight of the early component | | $[-7, 4]$ | $-1$ | 1 |
| `w_logr_tau1`, `w_logr_R1`, `w_ell_tau1`, `w_ell_R1` | history weights of the early channels | channel unit per regressor unit | $[-2, 2]$ (tau), $[-3, 3]$ (R) | 0 | 2 |
| `alpha_early` | learning rate shared by the early channels | | $[0, 1]$ | 0.01 | 10 |
| `sigma` | SD of log lick time in the timed component | log s | $[0.02, 3]$ | 0.3 | 5 |
| `b_z1`, `s1` | log median and width of the early log-normal (`lnmix2`) | log s | $[\log 0.02, \log 8]$, $[0.02, 3]$ | $\log 0.3$, 1.0 | 0.5, 2 |
| `alpha_w` | learning rate of the history weights (`'wRule'`) | | $[0, 1]$ | 0.01 | 10 |
| `w_z_tauR` | weight of $\log\tau_{t-1} r_{t-1}$ on $z$ | log s per log s | $[-3, 3]$ | 0 | 2 |
| `w_lsig_tau<k>`, `w_lsig_R<k>` | history weights of $\log\sigma$ | | $[-1, 1]$, $[-2, 2]$ | 0 | 2 |
| `alpha_v`, `gamma` | critic rate and discount (`td`) | | $[0, 1]$ | 0.01, 0.8 | 10, 10 |
| `alpha_q` | rate of the action-value weights (`q`) | | $[0, 1]$ | 0.05 | 5 |
| `lambda_s`, `c_sz`, `c_spi`, `c_ssig` | post-reward state: decay and weights on $z$, $\ell$, $\log\sigma$ | | $[0, 0.98]$, $[-2, 2]$, $[-3, 3]$, $[-2, 2]$ | 0.5, 0, 0, 0 | 1 |
| `lambda_b`, `eps_b` | forgetting and lapse of the `bayes` rule | | $[0.5, 0.999]$, $[0.005, 0.4]$ | 0.9, 0.05 | 1, 5 |

### Fit of one session

`ttFitSession` minimises the negative log posterior

$$-\sum_{t=1}^{n} \log p(\tau_t \mid \theta) + \frac{1}{2} \sum_i w_i (\theta_i - \mu_i)^2$$

within the bounds with `fmincon` (SQP, `ScaleProblem` true, at most 6000 function evaluations,
optimality tolerance $10^{-4}$, step tolerance $10^{-6}$). $\mu_i$ and $w_i$ are the prior mean and
precision of parameter $\theta_i$. The starts are, in order:

1. A start from the lick times: `b_z` at the median of the log lick times above their median,
   `b_logr` at $\log(1/\bar\tau)$, `b_ell` at $\mathrm{logit}\,0.2$, `sigma` at
   $\max(0.7\,\mathrm{SD}(\log\tau), 0.05)$, learning rates 0.005, threshold rates 0.05, history
   weights and covariate coefficients 0.
2. The prior mean.
3. Random points uniform within the bounds, with learning rates uniform in $[0, 0.05]$ and
   covariate coefficients uniform in $[-0.2, 0.2]$ (random stream seed 0).

`'nStarts'`, 1 uses the first start only. The start with the smallest objective is kept.
`ttForward` then runs the model through the session with the fitted parameters and returns the
per-trial quantities.

`ttFitSessionAll` fits each policy model with the default prior of `ttPrior` and `'nStarts'`, 3. The
model with before-cue terms has an additional first start at the fit of the same model without the
terms, with the covariate coefficients at 0.

### Parameter SD

`ttPosteriorSD` gives the posterior SD of every parameter by the Laplace approximation. The Hessian
$H$ of the negative log posterior at the estimate is computed by central finite differences with
step $h_j = 10^{-4} \max(1, \lvert\theta_j\rvert)$, and the SD of parameter $j$ is the square root
of element $j$ of the diagonal of $H^{-1}$. A parameter within $2 h_j$ of a bound is left out of
$H$ and has SD `NaN`. The SD is conditional on the prior and on the parameters at a bound.

### Fit of several sessions: empirical Bayes

`ttFitAnimalAll` calls `ttFitAnimal` for each policy model. The prior $(\mu, w)$ is estimated from
the sessions of the animal:

1. Start from the default prior of `ttPrior`.
2. Fit every session with one start under the current prior.
3. Compute the across-session mean $\bar\theta$ and variance $v$ (at least $10^{-4}$) of each
   parameter, and $w^{\mathrm{raw}} = \mathrm{clip}(3 / v, 0.5, 100)$.
4. Update $\mu \leftarrow 0.7\,\mu + 0.3\,\bar\theta$ (clipped to the bounds) and
   $w \leftarrow 0.7\,w + 0.3\,w^{\mathrm{raw}}$.
5. Repeat from step 2 at most `'ebIter'` times (default 8), and stop earlier when the change of $w$
   has norm below $10^{-3}$.

Each session is then fitted with `'nStarts'` starts (default 3) under the final prior, and the
parameter SD is computed under the final prior. Sessions with fewer than `'minTrials'` fitted
trials (default 50) are excluded from the procedure and receive no policy fit. When fewer than two
sessions remain, each is fitted under the default prior. Sessions are fitted in parallel when a
parallel pool is open, and no pool is started. The final prior is returned in `R.prior`.

A model with before-cue terms is fitted in two stages. The model without the terms is fitted first
by the empirical-Bayes procedure. In every empirical-Bayes round of the model with the terms, each
session has one fit that starts from its previous solution, and in the first round from the
parameters of the model without the terms with the covariate coefficients at 0. The final fit of
a session keeps the better of two starts: the previous solution, and the parameters of the model
without the terms with the covariate coefficients at 0.

### Per-trial quantities

`ttForward` runs the model with the fitted parameters through the fitted trials. In the trial table
of the wrappers each column is prefixed `rl_<label>_`. The columns and the information each one
uses are listed in [outputs.md](outputs.md#policy-model-columns).

### Evaluation tools

| function | content |
|---|---|
| `ttHeldOut(D, outDir)` | per session, parameters fitted on the first 70 % of the trials under the empirical-Bayes prior of the animal. The forward pass runs through the whole session and the last 30 % are scored: mean log-likelihood per trial (`ll`), $R^2$ and correlation of the predicted mean log lick time with the observed one (`R2log`, `rLog`), median absolute errors (`maeLog`, `mae`), coverage of the 10-90 % interval (`cover80`) and Kolmogorov-Smirnov distance of the probability integral transform (`ks`). Reference predictions: training median (`train_*`) and running median of the previous 20 licks (`run20_*`), each with a log-normal of the training width. Ceiling (`ceil_*`): the same scores on sessions simulated from the training fit. Optional shuffled-order null (`shuf_*`) |
| `ttCompare(outDir)` | in-sample and held-out summaries by phase, and paired within-session contrasts against a reference model with a sign-rank p value |
| `ttUpdateTest(outDir)` | per session, Spearman correlation between the predicted shift of the timed location, $u_z(t+1) - u_z(t)$, and the position of the next lick relative to the current location, $\log\tau_{t+1} - u_z(t)$, on trials whose next lick has early-component probability below 0.5, with a within-session permutation null |
| `ttRecovery(D, outDir)` | sessions simulated from known parameters on recorded delay schedules, refitted, generating against fitted values |
| `ttGradCheck` | analytic gradients against finite differences, normalisation, distribution function and median, and identity of the channel values between `ttSimulate` and `ttForward` |

## Static regressions

### Description

A static regression assumes that the log lick time of a trial is a weighted sum of the lick times
and outcomes of the previous trials of the session and, optionally, of the before-cue covariates
of the trial, plus noise. The weights (coefficients) are the same on every trial of the session,
and each session has its own coefficients. The model has two forms. The one-component form has
Student-t noise on log lick time, which limits the influence of lick times far from the prediction.
The two-component form is a mixture of a timed component around the predicted lick time and an
early component that follows neither the trial history nor the covariates. Sessions of one
training phase share a prior on the coefficients.

The bias is the typical log lick time of the session. The coefficient of a previous lick time
states how much of a deviation of that lick time carries over to the current trial: with a
coefficient of 0.2, a previous lick time that was twice as long is followed by a lick time that is
longer by the factor $2^{0.2} = 1.15$. The coefficient of a previous outcome states how the lick
time shifts after a rewarded trial relative to an unrewarded one. The coefficient of a before-cue
covariate states how the lick time changes with that covariate. The scale is the variability of
the timed licks that the regressors do not explain.

The output per trial is the predicted median, the difference between the observed and the
predicted log lick time, the probability that the lick came from the early component, and the log
density of the lick time.

### Model

With $L$ history lags (default 2), the design row and the location of trial $t$ are

$$x_t = (1,\ y_{t-1},\ \tilde r_{t-1},\ \dots,\ y_{t-L},\ \tilde r_{t-L},\ c_t), \qquad \mu_t = x_t^\top \theta$$

The design rows of a session are its fitted trials $\max(4, L + 1)$ to $n$. Every regressor other
than the constant is centred on its mean over the fitting rows of the session and keeps its unit.
An undefined value is set to 0 after centring.

Two components (`'model'`, `"mix"`):

$$p(\tau_t) = (1 - w)\,\mathrm{LN}(\tau_t; \mu_t, \sigma) + w\,\lambda e^{-\lambda \tau_t}$$

One component (`'model'`, `"t"`):

$$y_t = \mu_t + s\,e_t, \qquad e_t \sim t_{\nu}$$

with $t_{\nu}$ the Student t distribution with $\nu$ degrees of freedom.

| symbol | name in code | meaning | unit | bounds or prior |
|---|---|---|---|---|
| $\theta_1$ | `coef_bias` | location at the session means of the regressors | log s | prior SD 1 |
| $\theta$ on $y_{t-l}$ | `coef_T<l>` | coefficient of the log lick time at lag $l$ | log s per log s | prior SD $\kappa$ |
| $\theta$ on $\tilde r_{t-l}$ | `coef_R<l>` | coefficient of the outcome at lag $l$. A rewarded and an unrewarded trial differ by twice the coefficient | log s | prior SD $\kappa$ |
| $\theta$ on $c_t$ | `coef_<name>` | coefficient of the covariate `preCue_<name>` | log s per log unit | prior SD $\kappa$ |
| $\sigma$, $s$ | `scale` | SD of the timed component, or scale of the t distribution | log s | at least 0.02 |
| $\nu$ | `nu` | degrees of freedom (`Inf` for `"mix"`) | | $[1, 200]$ |
| $w$ | `wExp` | weight of the early component (0 for `"t"`) | | $[10^{-4}, 0.95]$ |
| $\lambda$ | `rateExp` | rate of the early component | 1/s | $[0.02, 20]$ |
| $\kappa$ | `tau` | prior SD of every coefficient other than the first | log s per regressor unit | chosen from a list, or 1 |

The prediction `pred` of a trial is the median of its distribution: the median of the mixture for
`"mix"` and $e^{\mu_t}$ for `"t"`.

### Fitting procedure

The coefficients are the maximum a posteriori estimate under the prior
$\theta \sim N(m_0, P_0)$ with $P_0 = \mathrm{diag}(1, \kappa^2, \dots, \kappa^2)$. The other
parameters are maximum-likelihood estimates. Both are found by expectation-maximisation, with at
most 500 iterations and a stop when the objective changes by less than $10^{-8}$ per row.

For `"mix"`, with $q_t$ the posterior probability of the timed component, $Q =
\mathrm{diag}(q_t)$ and $e_t = y_t - \mu_t$:

$$\theta = \left(\frac{X^\top Q X}{\sigma^2} + P_0^{-1}\right)^{-1} \left(\frac{X^\top Q y}{\sigma^2} + P_0^{-1} m_0\right)$$

$$\sigma^2 = \frac{\sum_t q_t e_t^2}{\sum_t q_t}, \qquad w = 1 - \frac{1}{N}\sum_t q_t, \qquad \lambda = \frac{\sum_t (1 - q_t)}{\sum_t (1 - q_t)\,\tau_t}$$

with $N$ the number of fitting rows. For `"t"` the weights are
$u_t = (\nu + 1) / (\nu + e_t^2 / s^2)$. The update of $\theta$ is the same with
$U = \mathrm{diag}(u_t)$ in place of $Q$ and $s$ in place of $\sigma$, $s^2$ is the mean of
$u_t e_t^2$, and $\nu$ maximises the likelihood every fifth iteration (`fminbnd` on $\log \nu$).

Prior of a group of two or more sessions (`'groups'`, default animal and phase). The prior mean
$m_0$ is the maximum-likelihood fit of the same model to the pooled fitting rows of the group. The
prior SD $\kappa$ is the value of `'tau'` (default 0.003, 0.01, 0.03, 0.1, 0.3, 1, 3) with the
largest sum over the sessions of the Laplace approximation of the log marginal likelihood,

$$\ell(\theta) + \log N(\theta; m_0, P_0) + \frac{d}{2} \log 2\pi - \frac{1}{2} \log \det H, \qquad H = \frac{X^\top W X}{\mathrm{scale}^2} + P_0^{-1}$$

with $\ell(\theta)$ the log-likelihood of the session at its estimate, $d$ the number of
coefficients and $W$ the weights $q_t$ or $u_t$ at convergence. A small $\kappa$ holds the session
coefficients close to the pooled fit, and a large $\kappa$ leaves them free.

Prior of a group with one session (`'single'`, `"weak"`, default). $m_0 = (\mathrm{median}(y), 0,
\dots, 0)$ and $\kappa$ is `'tauSingle'` (default 1).

The SD of a coefficient is the square root of the corresponding diagonal element of $H^{-1}$, with
the weights and the scale held fixed.

`'fitRows'`, `"first70"` fits the rows before the last 30 % of the trials and holds $\theta$ fixed
for the later rows. The default `"all"` fits every design row.

### Fit within the session wrappers

The wrappers fit `ttStaticRegFit` with two lags under four labels: `t` and `mix` without covariates,
and `t_cov` and `mix_cov` with the covariate set of the option `'covariates'` (default `"preCue"`).
`ttFitSessionAll` uses the prior of a single session. `ttFitAnimalAll` uses one group per training
phase, so the sessions of a phase share the pooled prior and a phase with one session takes the
prior of a single session. The trial-table columns are prefixed `sreg_<label>_`.

### Other static regressions

`ttStaticRegSession(B)` fits one coefficient vector per model to one session without a prior. Design
rows are trials 4 to $n$.

| model | equation | fit | prediction |
|---|---|---|---|
| `yang` | $\tau_t = c + a_1\tau_{t-1} + a_2\tau_{t-1}\tilde r_{t-1} + a_3\tau_{t-2} + a_4\tau_{t-2}\tilde r_{t-2} + e_t$ (the form of Yang et al., 2025) | least squares, normal density with the residual SD | fitted value (s) |
| `log1` | $y_t = c + a_1 y_{t-1} + a_2\tilde r_{t-1} + a_3 y_{t-2} + a_4\tilde r_{t-2} + e_t$, Student-t noise | maximum likelihood, `fminsearch` from the least-squares fit | exponential of the fitted value (median) |
| `log2` | the location of `log1` for a timed component mixed with an early component (weight $w$, rate $\lambda$) | maximum likelihood, `fminsearch` from $w = 0.1$ and $w = 0.3$ | median of the mixture |

Fit sets: `first70` (trials 4 to $\mathrm{round}(0.7n)$) and `whole` (trials 4 to $n$). Scored
trials: $\max(24, \mathrm{round}(0.7n) + 1)$ to $n$. Scores: `mae30` (s), `rLog30`, and `ll30`
(log(1/s)).

`ttHistoryRegression(T, outDir)` fits, per session, $v_t = b_0 + b_1 v_{t-1} + b_2 r_{t-1} +
b_3 v_{t-1} r_{t-1}$ by least squares, with $v$ the log lick time standardised within the session
and $r$ coded 0 or 1, on all trials and on subsets defined by the component of the current or
previous lick. The null permutes the previous-trial regressors across trials.

## Dynamic regressions

### Description

A dynamic regression assumes the weighted sum of the static regression and adds a bias that drifts
within the session. The bias is the typical log lick time of the animal at a given trial, and it
follows a random walk, for example while the animal learns a new required delay or while its
motivation changes. The coefficients of the trial history and of the before-cue covariates are
constant within the session. In the two-component model a fraction of the licks comes from an
early component that follows neither the drift nor the trial history.

A Kalman filter passes through the session once and predicts every trial from the earlier trials.
A smoother then estimates the bias of every trial from all trials of the session. The quantities
that the filter needs before it runs, the **settings**, are fitted on the session itself or on
other sessions. The step variance of the bias states how fast the typical lick time drifts from
trial to trial. The noise variance is the variability of the timed licks around the prediction.
The weight and the rate of the early component have the meaning that they have in the lick-time
distribution.

The output per trial is the bias before the trial with its SD, the bias given all trials of the
session, the predicted median, the difference between the observed and the predicted log lick
time, the probability that the lick came from the early component, and the log density of the lick
time.

### Two components: log-normal + exponential

Model name `"TR2_mix"`. The design row is

$$x_t = \left(1,\ \frac{y_{t-1} - m_1}{s_1},\ \frac{\tilde r_{t-1} - m_2}{s_2},\ \frac{y_{t-2} - m_3}{s_3},\ \frac{\tilde r_{t-2} - m_4}{s_4}\right)$$

with $m_j$ and $s_j$ the mean and SD of regressor $j$ over the fitting trials, so that
$x_t^\top b_t$ at average history equals the bias coefficient. With probability $1 - w$ the lick
comes from the timed component, $y_t = x_t^\top b_t + e_t$ with $e_t \sim N(0, s^2)$. With
probability $w$ it comes from the early component with rate $\lambda$. The coefficients
follow

$$b_t = b_{t-1} + \omega_t, \qquad \omega_t \sim N(0, s^2\,\mathrm{diag}(v)), \qquad b_0 \sim N(b^{(0)}, s^2\,\mathrm{diag}(p_0))$$

with $v = (v_{\mathrm{bias}}, 0, 0, 0, 0)$. The bias follows a random walk, and the history
coefficients are constant within the session. The prior variances are
$p_0 = (p_{0,\mathrm{bias}}, p_{0,\mathrm{hist}}, \dots, p_{0,\mathrm{hist}})$.

After each trial the posterior of $b_t$ is a two-term mixture. `ttKalmanMix` replaces it by the
normal distribution with the same mean and covariance (assumed-density filtering, Harrison and
Stevens, 1976). Let $P$ be the coefficient covariance in units of $s^2$ after the random-walk step,
$f_t = x_t^\top P x_t + 1$, $e_t = y_t - x_t^\top b$, $g = P x_t / f_t$, and $q_t$ the posterior
probability of the timed component. The update is

$$b \leftarrow b + q_t\,g\,e_t, \qquad P \leftarrow P - q_t\,g\,x_t^\top P + \frac{q_t (1 - q_t)}{s^2} (g e_t)(g e_t)^\top$$

The predictive density of trial $t$ is

$$p(\tau_t) = (1 - w)\,\mathrm{LN}\left(\tau_t;\ x_t^\top b_{t \mid t-1},\ \sqrt{s^2 f_t}\right) + w\,\lambda e^{-\lambda \tau_t}$$

where $b_{t \mid t-1}$ is the coefficient estimate from the trials before $t$. The prediction `pred`
is the median of this mixture.

### One component: Student t

Model name `"TR2_log_t"`. The design row and the random walk are those of `"TR2_mix"`, with
$y_t = x_t^\top b_t + e_t$ and $e_t$ Student t with $\nu$ degrees of freedom and scale $s$.
`ttKalmanT` writes the t distribution as a normal with variance $s^2/\omega_t$ and a
gamma-distributed weight $\omega_t$, replaces the weight by its expectation given the prediction
error,

$$\omega_t = \frac{\nu + 1}{\nu + e_t^2 / (s^2 f_t)}$$

and updates the coefficients with observation variance $s^2/\omega_t$ (Meinhold and Singpurwalla,
1989). A trial far from the prediction receives a small weight and moves the coefficients by a
small amount. The filter is approximate. The predictive density of $y_t$ is Student t with scale
$\sqrt{s^2 f_t}$, and `pred` is $\exp(x_t^\top b_{t \mid t-1})$.

### Before-cue covariates

A model name with the suffix `_cov` (`"TR2_mix_cov"`), or the option `'covariates'` of `ttRegModel`,
appends the transformed covariates $c_t$ to the design row. The covariate coefficients are constant
within the session, start at the least-squares estimate of the pooled fitting trials and share the
prior variance of the history coefficients. With covariates the regressors are scaled per session
(`'scaling'`, `"session"`): every regressor other than the bias is centred on its mean over the
design rows of the session and keeps its unit, and an undefined value is set to 0 after centring.
The coefficients are then in log s per log s (lick time), log s per unit of $\tilde r$ and log s
per log unit of a covariate, and the bias is the prediction at the session means. The centring
constants of a session are computed from all its design rows, so a prediction uses the earlier
trials, the settings and these constants.

### Smoothed bias

`ttKalmanSmooth` runs the fixed-interval (Rauch-Tung-Striebel) smoother over the filter output. With
$b_{t \mid t}$ and $P_{t \mid t}$ the filtered mean and covariance and $b_{t+1 \mid t}$,
$P_{t+1 \mid t}$ the predicted ones, for $t = n - 1, \dots, 1$

$$J_t = P_{t \mid t}\,P_{t+1 \mid t}^{-1}, \qquad b_{t \mid n} = b_{t \mid t} + J_t\,(b_{t+1 \mid n} - b_{t+1 \mid t}), \qquad P_{t \mid n} = P_{t \mid t} + J_t\,(P_{t+1 \mid n} - P_{t+1 \mid t})\,J_t^\top$$

The smoothed bias of trial $t$ is the expectation of the bias given all trials of the session
(`biasSmooth`, with SD `biasSmoothSD`). The filtered bias before the trial (`bias`, with SD
`biasSD`) uses the earlier trials only. For the two-component and Student-t models the smoother
inherits the approximation of the filter.

### Settings

The **settings** of a dynamic regression are the quantities that the filter needs before it runs:
the prior variances, the step variance, the noise variance, and the parameters of the early
component, together with the starting coefficients and the regressor centring and scaling.

| symbol | name in code | meaning | unit | search range |
|---|---|---|---|---|
| $p_{0,\mathrm{bias}}$ | `p0Bias` | prior variance of the starting bias, relative to $s^2$ | | $\log p_0 \in [-12, 6]$ |
| $p_{0,\mathrm{hist}}$ | `p0Hist` | prior variance of the starting history and covariate coefficients, relative to $s^2$ (equal to `p0Bias` for one-component models) | | $\log p_0 \in [-12, 6]$ |
| $v_{\mathrm{bias}}$ | `vBias` | variance of the per-trial step of the bias, relative to $s^2$ | | $\log v \in [-25, 2]$ |
| $s^2$ | `s2` | noise variance of the timed component, or squared scale of the t distribution | (log s)² | $\log s^2 \in [\log \hat s^2 - 8, \log \hat s^2 + 3]$ |
| $\nu$ | `nu` | degrees of freedom (`Inf` for the two-component model) | | $\nu = 2 + e^{a}$, $a \in [\log 0.5, \log 60]$ |
| $w$ | `wExp` | weight of the early component | | $\mathrm{logit}\, w \in [-7, 3]$, then clipped to $[10^{-4}, 0.95]$ |
| $\lambda$ | `rateExp` | rate of the early component | 1/s | $\log\lambda \in [\log 0.02, \log 20]$ |

$\hat s^2$ is the residual variance of the least-squares fit on the pooled fitting trials. The
starting coefficients $b^{(0)}$ and the regressor means and SDs are stored in `settingsJson` and in
`R.reg(k).settings.info`.

### Fitting procedure

The settings maximise the sum over the fitting sessions of the log one-step-ahead predictive
density, which is the marginal likelihood of the filter. The optimiser is `fminsearch` with `TolX`
and `TolFun` $10^{-3}$.

- `"TR2_mix"`. $b^{(0)}$ comes from least squares on the pooled fitting trials. Two starts with
  $p_{0,\mathrm{bias}} = 1$, $p_{0,\mathrm{hist}} = 0.1$, $v_{\mathrm{bias}} = 10^{-2}$ or
  $10^{-4}$, $s^2 = 0.5\,\hat s^2$, $w = 0.1$ or $0.3$ and $\lambda = 1/\bar\tau$, each with at most
  300 evaluations per setting. The objective carries the penalty
  $\frac{1}{2} (\log p_{0,\mathrm{bias}}/3)^2 + \frac{1}{2} ((\log v_{\mathrm{bias}} - \log
  10^{-3})/3)^2$. After the two starts, $b^{(0)}$ is refitted by weighted least squares with the
  posterior probabilities $q_t$ of the timed component, and the settings are refitted from the
  better start.
- `"TR2_log_t"`. $b^{(0)}$ comes from least squares. Two starts with $p_0 = 0.1$,
  $v_{\mathrm{bias}} = 10^{-2}$ or $10^{-4}$, $s^2 = 0.6\,\hat s^2$ and $\nu = 5$, each with at most
  400 evaluations per setting. No penalty.

The design rows of a session are its fitted trials $\max(4, L + 1)$ to $n$, with $L$ the number of
lags, so the first three fitted trials receive no prediction.

`ttRegFitSessions` has four schemes for the sessions on which the settings are fitted
(`'settings'`).

| scheme | settings fitted on | applied to |
|---|---|---|
| `"self"` | the session itself: all its trials (`'selfTrials'`, `"all"`, default) or its trials before the last 30 % (`"first70"`) | the same session |
| `"crossfold"` | within a group, the sessions in `sessionIndex` order are split into two folds by alternating order, and the settings are fitted on the sessions of one fold | the sessions of the other fold |
| `"pooled"` | all sessions of a group | the same sessions |
| `"auto"` (default) | `"crossfold"` for groups with two or more sessions, `"self"` otherwise | |

`ttFitSessionAll` uses `"self"` with all trials of the session. `ttFitAnimalAll` uses the option
`'regSettings'` (default `"auto"`) with one group per training phase. Within a phase with two or
more sessions the settings of each session come from the other fold of that phase, and a phase with
one session uses `"self"`. The scheme of each session is reported in `reg_<label>_settingsMode`. In
every scheme the prediction of trial $t$ uses the trials before $t$ and the settings.

The SD of a coefficient is its posterior SD after the last trial given the settings,
$\sqrt{s^2 P_{jj}}$.

### Other specifications

`ttRegModel(name, ...)` builds a specification. Names have the form
`<regressors><lags>_<scale>_<noise>` or `<regressors><lags>_mix`. Regressors are letters from `T`
(previous lick time, log s on the log scale), `R` (previous reward, 1 or $-1$), and `I`
($T \times R$), or `none` (bias only). `scale` is `log` (log lick time) or `sec` (lick time in s),
and `noise` is `gauss`, `t`, or `laplace`.

| option | values |
|---|---|
| `'which'` | coefficients that follow a random walk: `"bias"` (default), `"all"`, `"hist"`, `"none"` (all constant, recursive least squares from the starting coefficients) |
| `'mix'` | two-component model: `"const"` (default, $w$ and $\lambda$ constant), `"online"` ($w$ and $\lambda$ updated within the session from the earlier trials with fitted prior counts `nW`, `nR`), `"hist"` ($\mathrm{logit}\, w_t$ linear in the design row and the long-delay block indicator) |
| `'drive'` | added regressors with constant coefficients built from all earlier outcomes of the session: `"cumR"`, `"cumR2"`, `"leak5"`, `"leak20"`, `"leak50"` |
| `'block'` | one-component models: separate bias (`"bias"`) or bias and history coefficients (`"all"`) for the short and long delay of a two-delay session |
| `'centre'` | true (default) centres and scales the regressors, false scales only. Applies to `'scaling'`, `"pooled"` |
| `'covariates'` | `"none"` (default), a set name of `ttCovariateNames`, or a list of column names |
| `'scaling'` | `"pooled"`: regressors centred and divided by their SD over the pooled fitting rows. `"session"`: regressors centred per session and left in their own units. `"auto"` (default): `"pooled"` without covariates, `"session"` with covariates |

### Per-trial quantities

In the trial table of the wrappers each column is prefixed `reg_<label>_`. The columns and the
information each one uses are listed in [outputs.md](outputs.md#dynamic-regression-columns).

## Hierarchical regressions

### Description

A hierarchical regression fits all sessions of a cohort, or of one animal, in one model. It assumes
the static regression within every session, and it assumes that the coefficients of the sessions
are related: the sessions of one animal resemble each other, and the animals of a cohort resemble
each other. The coefficients of a session are the sum of three parts. The first part is given by
labels of the session, such as its training phase, through fixed effects. The second part is a
random effect shared by all sessions of the animal. The third part is a random effect of the
session. A session with few trials is drawn towards the value expected for its animal and training
phase. A second form lets the bias follow a random walk within the session, as in the dynamic
regression.

The fixed effects state how the bias and the other coefficients change with the training phase and
with the session number. The SD of the animal random effects states how much animals differ from
each other, and the SD of the session random effects how much the sessions of one animal differ.
Group labels of the animals enter a separate test only, which estimates the difference of a
coefficient between two groups of animals in every training phase.

The output is, per session, the coefficients with their posterior SD, and per trial the predicted
median, the probability that the lick came from the early component, and the log density of the
lick time.

### Static model

Row $t$ belongs to session $s$ of animal $a(s)$ in training phase $k(s)$. The rows of a session are
its cued trials with a positive lick time in trial order, and the design rows are positions
$\max(4, L + 1)$ to $n$.

$$\mu_t = x_t^\top \theta_s, \qquad \theta_s = B f_s + u_{a(s)} + v_s$$

$$u_a \sim N(0, \mathrm{diag}(S_u)), \qquad v_s \sim N(0, \mathrm{diag}(S_v^{k(s)}))$$

$B$ is a $d \times p$ matrix of fixed effects, $f_s$ the vector of $p$ session-level terms, $u_a$
the animal effect and $v_s$ the session effect. Every session-level term enters every coefficient.

Two components (`'noise'`, `"mix"`, default):

$$p(\tau_t) = (1 - \pi_s)\,\mathrm{LN}(\tau_t; \mu_t, \sigma_s) + \pi_s\,\lambda_s e^{-\lambda_s \tau_t}$$

$$\log \sigma_s = g_{k} + g^{A}_{a} + g^{S}_{s}, \qquad \mathrm{logit}\,\pi_s = h_{k} + h^{A}_{a} + h^{S}_{s}, \qquad \log \lambda_s = c_{k} + c^{A}_{a} + c^{S}_{s}$$

Each scale parameter of a session is the sum of a phase effect, an animal effect, and a session
effect. The animal and session effects are normal with mean 0 and one variance per effect and
level.

One component (`'noise'`, `"t"`):

$$y_t = \mu_t + s_s\,e_t, \qquad e_t \sim t_{\nu_k}, \qquad \log s_s = g_{k} + g^{A}_{a} + g^{S}_{s}$$

Regressors $x_t$ (option `'regressors'`):

| set | regressors | definition |
|---|---|---|
| `history` | `logLick<l>`, `reward<l>` | $y$ and $\tilde r$ of the row at lag $l = 1, \dots, L$ (`'lags'`, default 2) |
| `preCue` | the nine columns of `"preCue"` | $\mathrm{sign}(c) \log(1 + \lvert c \rvert)$ clipped to $[-12, 12]$ |
| `within` | `logTrialNum`, `cumRewards` | $\log(1 + \mathrm{trialNum})$, and the number of rewarded trials of the session before trial $t$ divided by 100 |

Every regressor other than the intercept is centred and scaled with the mean and SD of the fitting
rows of its phase, and an undefined value is set to 0 afterwards. The intercept is the location at
the phase average of the regressors, in log s. A slope is in log s per SD of its regressor.

Session-level terms $f_s$ (option `'fixedEffects'`):

| term | columns of $f_s$ |
|---|---|
| `constant` | 1 |
| `phase` | one indicator per phase |
| `session` | `logSessionIndex` (log of the session index), `stageIndex` (position of the session within its training stage), and `logDaysSincePrev` (log of one plus the calendar days since the previous session of the animal), each centred and scaled over sessions, with undefined values set to 0 |
| `'extraFixed'` | numeric columns of `D.sessions`, added unchanged |

The default is `"phase+session"`. With one animal in the dataset the model has no animal level:
$\theta_s = B f_s + v_s$, and the animal effects of the scale parameters are absent.

| symbol | field of the fit | meaning | unit |
|---|---|---|---|
| $B$ | `fit.B`, `fit.seB`, `fit.fixed` | fixed effects with standard errors | log s (intercept), log s per SD of the regressor (slopes), per unit of the term |
| $\sqrt{S_u}$ | `fit.sdUpper` | SD of the animal effect of each coefficient | as the coefficient |
| $\sqrt{S_v^{k}}$ | `fit.sdSession` | SD of the session effect of each coefficient, per phase (`'sessionVariance'`, `"phase"`) or pooled (`"pooled"`) | as the coefficient |
| $g_k$, $h_k$, $c_k$ | `fit.scale.phase` | phase effects of $\log\sigma$, $\mathrm{logit}\,\pi$ and $\log\lambda$ | log units |
| SD of the scale effects | `fit.scale.sd` | SD of the animal and session effects of each scale parameter | log units |
| $\nu_k$ | `fit.scale.phase.nu` | degrees of freedom per phase (`"t"`) | |
| $\theta_s$ | `fit.sessions.theta`, `thetaSD` | posterior mean and SD of the coefficients of each session | as the coefficient |
| $\sigma_s$, $\pi_s$, $\lambda_s$ | `fit.sessions.sigma`, `pi`, `lambda` | scale parameters of each session | log s, none, 1/s |

### Fitting procedure of the static model

`ttHierFit` uses variational expectation-maximisation. The posterior is approximated by the product
of a factor over the per-row latent variables (component indicators for `"mix"`, weights for `"t"`)
and a joint normal factor over $B$, $u$, and $v$.

1. The row weights are updated. For `"mix"`, $q_t$ is the posterior probability of the timed
   component and the row precision is $q_t / \sigma_s^2$. For `"t"`,
   $w_t = (\nu + 1) / (\nu + E[e_t^2] / s_s^2)$. In both cases
   $E[e_t^2] = (y_t - x_t^\top E\theta_s)^2 + x_t^\top \mathrm{Cov}(\theta_s)\,x_t$.
2. The coefficients are updated. Given the row weights the location model is linear and normal. The
   joint posterior of $B$ (flat prior), $u$, and $v$ is computed exactly from per-session
   cross-products: $v_s$ is integrated out per session, $u_a$ per animal, and $B$ follows by
   generalised least squares.
3. The variances are updated. $S_u$ and $S_v$ are the means of the posterior second moments of $u$
   and $v$. A phase with fewer than three fitted sessions takes the variance pooled over all
   sessions.
4. The scale effects are updated. The phase, animal, and session effects of the scale parameters are
   maximum a posteriori estimates given the expected sufficient statistics (Newton iterations).
   Their variances come from the mode and a diagonal Laplace curvature. $\nu_k$ is maximised in one
   dimension every fifth iteration.

The iteration stops after `'maxIter'` iterations (default 200), or after iteration 42 when no
random-effect SD has changed by more than `'tol'` (default $5 \times 10^{-4}$) over five
iterations. Starting values: $S_v$ = 1 (intercept) and 0.05 (slopes), $S_u$ = 0.3 and 0.02,
$\sigma$ = 0.8 times the SD of $y$ per phase, $\pi = 0.1$, $\lambda$ = one over the mean lick time
per phase, $\nu = 5$, and effect variances 0.05 ($\log\sigma$), 0.5 (animal effects of
$\mathrm{logit}\,\pi$ and $\log\lambda$) and 0.3 (session effects).

The standard error of a fixed effect is the square root of the corresponding diagonal element of
the inverse marginal precision of $B$, with $u$ and $v$ integrated out and the row weights fixed.

The predictive distribution of a row has the log-normal location $x_t^\top E\theta_s$ and variance
$\sigma_s^2 + x_t^\top \mathrm{Cov}(\theta_s)\,x_t$, with $\pi_s$ and $\lambda_s$ (`"mix"`), or the
t scale $\sqrt{s_s^2 + x_t^\top \mathrm{Cov}(\theta_s)\,x_t}$ (`"t"`). `'fitRows'` selects the rows
that enter the fit. `ttHierPredict` predicts every design row, and `fit.llFit` and `fit.llHeldOut`
are the mean log predictive density of the lick time over the fitting rows and over the other
design rows.

### Random-walk intercept

`ttHierDyn` takes the static fit (`"mix"`) and lets the intercept of every session follow a random
walk.

$$\mu_t = x_t^\top \theta_t, \qquad \theta_t = \theta_{t-1} + \epsilon_t, \qquad \epsilon_t \sim N(0, \mathrm{diag}(q_k, 0, \dots, 0))$$

$$\theta_0 \sim N\left(B f_s + \hat u_{a,-s},\ \ \mathrm{diag}(S_v^{k}) + C_{a,-s}\right)$$

The other coefficients are constant within the session, and the scale parameters have the form of
the static model. $\hat u_{a,-s}$ and $C_{a,-s}$ are the posterior mean and covariance of the animal
effect given the other sessions of the animal. They are computed from the session likelihoods of
the static fit with its row weights and $S_u$ held fixed. With $\Lambda_r$ and $\eta_r$ the
precision and linear term of session $r$ for $B f_r + u_a$,

$$C_{a,-s} = \left(\sum_{r \ne s} \Lambda_r + \mathrm{diag}(S_u)^{-1}\right)^{-1}, \qquad \hat u_{a,-s} = C_{a,-s} \sum_{r \ne s} (\eta_r - \Lambda_r B f_r)$$

where the sums run over the other sessions $r$ of animal $a$.

Without an animal level the prior is $N(B f_s, \mathrm{diag}(S_v^{k}))$. The filter is the
two-component assumed-density filter of the dynamic regression in absolute units, run through
every design row of the session.

$B$, $S_v^{k}$, the step variances $q_k$ and the scale effects maximise the sum over the fitting
rows of the log one-step-ahead predictive density plus the normal log prior of the animal and
session scale effects, whose variances are held at the static estimates. The optimiser is L-BFGS
(`fminunc`, 20 corrections) with the gradient from the adjoint recursion of the filter. It starts
from the static estimates and $q_k$ = `'stepVar0'` (default $1.5 \times 10^{-4}$ (log s)² per
trial), and stops after `'maxIter'` iterations (default 60) or at first-order optimality $10^{-7}$
or step $10^{-10}$. `dyn.step` holds $\sqrt{q_k}$ per phase (log s per trial).

### Group test

`ttHierGroupTest` extends the static model with further columns of $f_s$ and tests them. The group
labels enter this model only.

- A stratum is a set of animals that contains the two groups of a pair, for
  example a mouse line (`'stratum'`). One indicator per stratum and phase is added, except a
  reference stratum per phase.
- For every pair of groups (`'pairs'`) and every phase with animals of both
  groups, an indicator of the sessions of the first group is added.

The added columns enter the coefficients named by `'coefficients'` (default: intercept, the history
regressors at lag 1, and the before-cue covariates) and are fixed at 0 for the others. A **group
effect** is the coefficient of a group-and-phase column: first group minus second group of the same
stratum and phase, in log s (intercept) or log s per SD of the regressor (slopes).

With `'refit'`, false (default) the row weights, variance components, and scale effects
are those of the static fit, which was estimated without the group labels, and $B$ of the extended
model follows by generalised least squares. With `'refit'`, true they are estimated by
expectation-maximisation on the extended model with the observed labels.

Two tests are computed.

- For the Wald test, the standard error comes from the inverse marginal precision of $B$. Joint
  chi-square statistics $b^\top V^{-1} b$ are computed per pair (all phases and coefficients), per
  pair and coefficient (over phases), and per pair and phase (over coefficients).
- For the permutation test, the labels of a pair are permuted over its animals with the group sizes
  kept, `'nPerm'` draws (default 1000). A draw that leaves a group-and-phase cell without animals of
  one group is discarded. Row weights, variance components, and scale effects are held at the values
  of the estimation step, $B$ is estimated again by generalised least squares, and the joint
  statistics are recomputed. The p value is (1 + number of draws with a statistic at or above the
  observed one) / (1 + draws kept).

With `'refit'`, false the statistic is the same function of the labels for the observed assignment
and for every permutation draw. With `'refit'`, true the row weights and variance components carry
information from the observed labels, and the permutation draws reuse them.

Rejection rate of the joint permutation test of a pair (all coefficients and phases) at the 0.05
level, on cohorts simulated by `ttHierSimulate` without a group effect, with 199 draws:

| simulated cohorts | tests | `'refit'`, false | `'refit'`, true |
|---|---|---|---|
| 40 cohorts, 2 lines of 6 + 6 animals, 4 phases | 80 | 0.013 | 0.200 |
| 100 cohorts, 3 lines of 12 + 8, 15 + 8, and 7 + 6 animals, 6 phases | 300 | 0.047 (95 % interval 0.026 to 0.077) | 0.203 (0.159 to 0.253) |

### Functions

| function | content |
|---|---|
| `ttHierFit` | static hierarchical regression |
| `ttHierDyn` | hierarchical regression with a random-walk intercept |
| `ttHierPredict` | per-trial predictive distribution and per-session coefficients of either fit |
| `ttHierCoefTable` | per-session coefficient table with one column per coefficient |
| `ttHierGroupTest` | group effects with Wald and permutation tests |
| `ttHierPlot` | fixed effects or group effects with 95 % intervals |
| `ttHierSimulate` | simulated cohort drawn from the static model |
| `ttFitCohort` | static fit, fit with the random-walk intercept, predictions, and group test in one call, with result tables and files |

## Recurrent network

### Description

The recurrent network makes no assumption about how the lick time depends on the earlier trials.
A gated recurrent unit (GRU) reads the trials of a session in order and keeps a vector that
summarises the trials read so far. From this vector and the before-cue covariates of the next
trial the network gives the distribution of the lick time of that trial: a mixture of six
log-normal components and one exponential component. The weights of the network are shared by all
sessions and animals and are trained on the animals of all folds but one. Every trial is predicted
by networks that were trained without its animal, so every scored trial is a held-out trial.

The network has no parameter that describes one session. Its output per trial is the predicted
median, the log density of the lick time, and the value of the predicted distribution function at
the lick time. Its scores give a reference for the scores of the other model families: they show
how well lick times are predicted from the same inputs when the form of the dependence on the
trial history is learned from other animals.

### Model, training, and outputs

The inputs of trial $t$ are the lick time and outcome of the previous trial, the position of the
trial in the session, and the before-cue covariates of the trial. The architecture, the training
procedure, the command-line options, and the output files are described in
[python/README.md](../python/README.md). The package is optional and runs in Python.

## References

Harrison, P. J. and Stevens, C. F. (1976). Bayesian forecasting. *Journal of the Royal Statistical
Society, Series B* 38, 205-247.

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
