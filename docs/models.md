# Model definitions

The package fits four model branches to the first-lick times of a session: lick-time distribution
families, reinforcement-learning policy models, dynamic regressions and static regressions. This
page gives the definition, the parameters, the fitting procedure and the per-trial output of each
branch. The output tables are described in [outputs.md](outputs.md).

## Notation

| symbol | meaning | units |
|---|---|---|
| $t$ | index of a fitted trial within its session, in trial order | |
| $\tau_t$ | lick time: time from the cue to the first lick | s |
| $r_t$ | reward, 1 when $\tau_t \ge d_t$, 0 otherwise | |
| $d_t$ | required delay of trial $t$ | s |
| $n$ | number of fitted trials of the session | |
| $\mathrm{LN}(\tau; m, s)$ | log-normal density with log median $m$ and log-scale SD $s$ | 1/s |

$\mathrm{LN}(\tau; m, s) = \dfrac{1}{\tau s \sqrt{2\pi}} \exp\left(-\dfrac{(\log \tau - m)^2}{2 s^2}\right)$.
Logarithms are natural. The fitted trials of a session are its cued trials (outcome 0 or 1, a
first lick after the cue and a defined delay) after the trials removed by `dropFirst`. Every model
works on the fitted trials in order, so the previous trial of a model is the previous fitted trial.
Trials without a lick, no-cue trials and dropped trials enter neither the history terms nor the
learning updates.

## Lick-time distribution families

### Description

A distribution family treats the lick times of a session, or of one delay block, as independent
draws from a single distribution. It describes the shape of the lick-time distribution and carries
no trial-to-trial dependence. The log-normal + exponential family (`ln_exp`) describes two kinds of
licks: licks timed relative to the cue, which cluster around a typical time on a logarithmic scale,
and licks emitted at a constant rate from the cue onward, which account for most of the earliest
lick times. The posterior probability that a lick belongs to the exponential component is reported
for every trial.

### Log-normal + exponential

$$p(\tau) = (1 - w)\,\mathrm{LN}(\tau; \mu, s) + w\,\lambda e^{-\lambda \tau}$$

$$q_{\mathrm{early}}(\tau) = \frac{w \lambda e^{-\lambda \tau}}{p(\tau)}$$

| parameter (`theta` element) | summary name | meaning | units |
|---|---|---|---|
| `theta(1)` $=\mu$ | `median_s` $= e^{\mu}$ | median of the timed (log-normal) component | s |
| `theta(2)` $=\log s$ | `width_log` $= s$ | SD of log lick time in the timed component | log s |
| `theta(3)` $=\log \lambda$ | `rate_per_s` $= \lambda$ | rate of the exponential component | 1/s |
| `theta(4)` $=\mathrm{logit}\, w$ | `weight_exp` $= w$ | weight of the exponential component | |

The fit maximises the log-likelihood $\sum_t \log p(\tau_t)$ with `fminunc` (quasi-Newton, at most
2000 iterations and 4000 function evaluations, optimality tolerance $10^{-7}$, step tolerance
$10^{-9}$) from three starts and keeps the start with the largest likelihood. The starts combine
three log-normal starts (mean and SD of $\log \tau$, the log median of the upper half of the lick
times with $s = 0.3$, and the mean of $\log \tau$ plus 0.2 with 0.7 times its SD), the rates
$1/\bar\tau$, $0.5/\bar\tau$ and $2/\bar\tau$, and the weights 0.05, 0.2 and 0.4. No prior is used.
The median of the fitted mixture (`predMedian`) is found by bisection on its CDF.

### Fit within the session wrappers

`ttFitSessionAll` and `ttFitAnimalAll` fit the family named by `distFamily` (default `'ln_exp'`)
to the fitted trials of each session (unit `"session"`) and, when the session has more than one
delay level, to every delay block. Delay levels are the delays rounded to 0.05 s, and a level with
at least `minBlock` trials (default 80) is a block (unit `"delay 1.00 s"`, for example). Per trial,
the wrappers report the posterior probability of the early component under the session fit
(`dist_pEarly`) and under the fit of the trial's block (`dist_pEarlyBlock`), and the log density of
the lick time under the session fit (`dist_logLik`). The early component is the exponential
component of `ln_exp` and the log-normal with the smaller median of `lnmix2` and `lnmix3`. Other
families return `NaN` for these columns. The parameters are fitted to all trials of the unit, so
the per-trial values of a trial depend on the lick times of the whole session.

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
| `ln_race` | first of a log-normal and a constant-rate process: $f_{LN}(\tau) e^{-h\tau} + h e^{-h\tau} (1 - F_{LN}(\tau))$ | 3 | `fminunc`, 3 starts |
| `lnmix2` | two log-normals | 5 | EM on $\log \tau$ (`fitgmdist`, 3 replicates), then `fminunc` |
| `lnmix3` | three log-normals | 8 | as `lnmix2` |

$T$ is 1.001 times the largest lick time of the fitted (training) trials.

### Cross-validated comparison

`ttDistCV(D, outDir)` fits each family to every session with at least `minTrials` (80) cued trials
and to every delay block (delay rounded to 0.05 s) with at least `minBlock` (80) trials, under
three schemes: `full` (all trials, in-sample log-likelihood per trial and BIC), `random5` (5-fold
random split) and `forward` (first 70 % of the trials fitted, last 30 % scored). Held-out scores
are the mean log-likelihood per trial (`testLL`), the Kolmogorov-Smirnov distance between the
held-out lick times and the fitted CDF (`testKS`), the fraction of held-out lick times inside the
10-90 % predictive interval (`cover80`) and the median absolute error of the predictive median
(`medAE`, s). `ttDistSummary` tabulates the scores relative to a reference family by phase and
writes the fitted component quantities per unit. `ttDistGOF` compares the fit of one family on half
of a session with the agreement between two random halves of the same session. `ttDistNoCue`
compares licking on no-cue trials with the fitted exponential component.

## Policy models

### Description

A policy model treats the lick time of each trial as a draw from a distribution (the policy) whose
parameters change from trial to trial. The policy is a mixture of a timed component, a log-normal
whose median is the mouse's current typical lick time, and an early component, an exponential (or
a second log-normal) that accounts for licks emitted soon after the cue regardless of the delay.
The median of the timed component can depend on the previous trial's lick time and outcome
(history terms) and can be moved after every outcome by a learning rule. The models differ in the
learning rule.

- Static: the policy is the same on every trial of the session.
- History: the timed median follows the previous lick time and the previous reward through fixed
  weights.
- Policy gradient: after every trial the timed median moves in the direction that makes the
  current lick more probable, scaled by the reward prediction error (reward minus the running
  reward rate). A reward above the expected rate pulls the median towards the lick that earned it.
  An omission pushes it away from the lick.
- Unsigned error: the same direction, scaled by the size of the prediction error, so that every
  surprising outcome pulls the median towards the lick.
- Threshold tracking: the timed median follows an estimate of the delay. The estimate moves only
  when an outcome shows that it is wrong. A reward for a lick earlier than the estimate lowers it
  towards that lick, and an omission for a lick later than the estimate raises it towards that
  lick. All other outcomes leave it unchanged.

### Policy families

`ttPolicy` evaluates three families. Every quantity of the policy is a channel with an unconstrained
value $u_c(t)$.

| family | $p(\tau_t)$ | channels |
|---|---|---|
| `ln` | $\mathrm{LN}(\tau; z, \sigma)$ | $z$ |
| `lnexp` | $(1 - \pi)\,\mathrm{LN}(\tau; z, \sigma) + \pi\,\rho_E e^{-\rho_E \tau}$ | $z$, $\log \rho_E$, $\ell$ |
| `lnmix2` | $(1 - \pi)\,\mathrm{LN}(\tau; z, \sigma) + \pi\,\mathrm{LN}(\tau; z_1, s_1)$ | $z$, $z_1$, $\ell$ |

$z$ is the log median of the timed component, $\rho_E$ the rate of the exponential component (1/s),
$z_1$ and $s_1$ the log median and width of the early log-normal, and $\pi = 1/(1 + e^{-\ell})$ the
weight of the early component. The width $\sigma$ is a constant of the session unless `width` says
otherwise. The responsibility of the early component given the lick is
$\mathrm{resp}_t = \pi f_E(\tau_t) / p(\tau_t)$ with $f_E$ the early component's density. The score
$g_c(t) = \partial \log p(\tau_t) / \partial u_c$ is, for `lnexp`,

$$g_z = (1 - \mathrm{resp})\frac{\log\tau - z}{\sigma^2}, \qquad
g_{\log\rho_E} = \mathrm{resp}\,(1 - \rho_E \tau), \qquad g_\ell = \mathrm{resp} - \pi .$$

### Trial-to-trial dependence of a channel

With one lag (`nLags` 1) the regressors of trial $t$ are $h_t = (\log \tau_{t-1}, r_{t-1})$ and
$x_t = (1, h_t)$. With two lags $x_t = (1, \log\tau_{t-1}, \log\tau_{t-2}, r_{t-1}, r_{t-2})$.
Reward enters as 0 or 1. The options `timed` (channel $z$) and `early` (the other channels) select
one mode per group.

| mode | $u_c(t)$ | updated after trial $t$ |
|---|---|---|
| `fixed` | $b_c$ | nothing |
| `history` | $b_c + w_c^\top h_t$ | nothing |
| `learn` | $b_c(t)$ | the intercept $b_c$, by the learning rule |
| `historyLearn` | $W_c(t)^\top x_t$ | all of $W_c$ (policy gradient) or the intercept (other rules) |

The weights start at the fitted values $W_c(1) = (b_c, w_c)$. During the first `warmup` trials
(default 10) the regressors are $x_t = (1, 0, \dots, 0)$ and no channel is updated. The reward rate
$\bar r_t$ is updated from the first trial.

### Learning signal

| `signal` | $\delta_t$ | state |
|---|---|---|
| `rate` (default) | $r_t - \bar r_t$ | $\bar r_t = (1 - \beta)\,\bar r_{t-1} + \beta r_t$, $\bar r_0 = 0$, $\beta = 0.02$ |
| `unsigned` | $\lvert r_t - \bar r_t \rvert$ | as `rate` |
| `td` | $r_t - \bar r_t + \gamma V - V$ | $V \leftarrow V + \alpha_v \delta_t$ |
| `q` | $r_t - Q(\tau_t)$ | $Q(\tau) = v^\top (1, \log\tau, \log^2\tau)$, $v \leftarrow v + \alpha_q \delta_t (1, \log\tau_t, \log^2\tau_t)$ |
| `raw` | $r_t$ | |

The reward rate $\bar r_t$ includes the reward of trial $t$, so for `rate`
$\delta_t = (1 - \beta)(r_t - \bar r_{t-1})$. The output column `rl_<label>_rho` holds
$\bar r_{t-1}$, the rate before the trial.

### Learning rules for the timed location

| `rule` | update after trial $t$ | parameters |
|---|---|---|
| `pg` (policy gradient) | $\Delta_t = \alpha_z \delta_t g_z(t)$. With `historyLearn` $W_z \leftarrow W_z + \Delta_t x_t$, with `learn` $b_z \leftarrow b_z + \Delta_t$ | `alpha_z` |
| `pg` with `signal` `unsigned` (unsigned error) | the same with $\delta_t = \lvert r_t - \bar r_t \rvert$ | `alpha_z` |
| `threshold` (threshold tracking) | $B_t = b_z - m$. If $r_t = 1$ and $\log\tau_t < B_t$, $\Delta_t = \alpha_{\downarrow}(\log\tau_t - B_t)$. If $r_t = 0$ and $\log\tau_t > B_t$, $\Delta_t = \alpha_{\uparrow}(\log\tau_t - B_t)$. Otherwise $\Delta_t = 0$. Then $b_z \leftarrow b_z + \Delta_t$ | `alpha_up`, `alpha_down` (equal when `tieRates`, default true), `m_z` (when `margin`, default false, otherwise $m = 0$) |
| `stepq` | $Q(\tau) = \mathrm{logistic}((\log\tau - B)/\kappa)$, $\kappa = 0.15$, $B = b_z - m$, $b_z \leftarrow b_z + \alpha_z (r_t - Q(\tau_t))\,\partial Q / \partial B$ | `alpha_z`, `m_z` |
| `bayes` | log posterior over $B$ on 120 grid points in $[\log 0.03, \log 8]$, updated as $\lambda_b \log \mathrm{post} + \log L$ with $L = \epsilon_b + (1 - 2\epsilon_b)[B \le \log\tau_t]$ when rewarded and $\epsilon_b + (1 - 2\epsilon_b)[B > \log\tau_t]$ when not. The intercept is replaced by the posterior mean plus $m$ | `lambda_b`, `eps_b`, `m_z` |
| `shift` | $b_z \leftarrow b_z - \alpha_z \delta_t$, $\alpha_z \in [-1, 1]$ | `alpha_z` |
| `qmax` | $b_z \leftarrow b_z + \alpha_z(\arg\max_{\log\tau} Q - b_z)$, requires `signal` `q` | `alpha_z` |

The policy-gradient rule is REINFORCE with a reward-rate baseline (Williams, 1992). The
unsigned-error rule weights the same gradient by the magnitude of the prediction error, in the
spirit of the associability of Pearce and Hall (1980). With `historyLearn` and the policy-gradient
rule the history weights move with the intercept, $W_z \leftarrow W_z + \Delta_t (1, h_t)$.

When the early channels are in a learning mode they always follow the policy gradient with the same
signal, $b_c \leftarrow b_c + \alpha_{\mathrm{early}}\,\delta_t\,g_c(t)$ (or $W_c \leftarrow W_c +
\alpha_{\mathrm{early}}\,\delta_t\,g_c(t)\,x_t$ with `historyLearn`). One learning rate,
`alpha_early`, is shared by $\log\rho_E$ and $\ell$ (`earlyShareAlpha`, default true).

### Optional terms

| option | effect | parameters |
|---|---|---|
| `wRule` `'pg'` or `'unsigned'` | the history weights of $z$ learn: $w_z \leftarrow w_z + \alpha_w \delta_t g_z(t) h_t$ (with $\lvert\delta_t\rvert$ for `'unsigned'`) | `alpha_w` |
| `interaction` true | adds $w_{z,\tau R} \log\tau_{t-1} r_{t-1}$ to $z$ | `w_z_tauR` |
| `width` `'history'` | $\log\sigma_t = \log\sigma + w_{\sigma}^\top h_t$ | `w_lsig_tau<k>`, `w_lsig_R<k>` |
| `state` true | post-reward state $s_t = \lambda_s s_{t-1} + r_{t-1}$ added to $z$ ($c_{sz} s_t$) and to $\ell$ ($c_{s\pi} s_t$) | `lambda_s`, `c_sz`, `c_spi` |
| `width` `'state'` (with `state`) | $\sigma_t = \sigma e^{c_{s\sigma} s_t}$ | `c_ssig` |
| `nLags` 2 | two lags in $h_t$ | `w_<c>_tau2`, `w_<c>_R2` |

### Model names

`ttModel` returns `model.shortName`, built from the options:

    <family>_T<timed>_E<early>[_S<signal>][_R<rule>][_tworates][_margin][_W<wRule>][_int][_sig<width>][_state][_lag2]

`_S<signal>` appears when the signal is other than `rate`, `_R<rule>` when the rule is other than
`pg`, `_tworates` when `tieRates` is false and `_sig<width>` when `width` is other than `fixed`. The
family `ln` has no early component, and its names start with `ln_T<timed>`.

| label in the wrappers | `ttModel` arguments | `shortName` | parameters |
|---|---|---|---|
| `static` | `'family','lnexp','timed','fixed','early','fixed'` | `lnexp_Tfixed_Efixed` | `b_z`, `b_logr`, `b_ell`, `sigma` |
| `policyGradient` | `'family','lnexp','timed','historyLearn','early','fixed','signal','rate','rule','pg'` | `lnexp_ThistoryLearn_Efixed` | `b_z`, `w_z_tau1`, `w_z_R1`, `alpha_z`, `b_logr`, `b_ell`, `sigma` |
| `threshold` | `'family','lnexp','timed','historyLearn','early','historyLearn','rule','threshold'` | `lnexp_ThistoryLearn_EhistoryLearn_Rthreshold` | `b_z`, `w_z_tau1`, `w_z_R1`, `alpha_up`, `b_logr`, `w_logr_tau1`, `w_logr_R1`, `alpha_early`, `b_ell`, `w_ell_tau1`, `w_ell_R1`, `sigma` |

These three are the defaults of `ttFitSessionAll` and `ttFitAnimalAll`. `ttModelSet('core')` lists
the reference set of the across-animal pipeline: `lnexp_Tfixed_Efixed`, `lnexp_Thistory_Efixed`,
`lnexp_ThistoryLearn_Efixed`, `lnexp_ThistoryLearn_Efixed_Sunsigned` and
`lnexp_ThistoryLearn_Efixed_Rthreshold`. In this set the threshold-tracking model has a fixed early
component. `ttModelSet` also provides the sets `'families'`, `'early'`, `'signals'` and
`'extended'`.

### Parameters

Bounds are those of `ttModel`. The prior mean and precision are the defaults of `ttPrior`, which
also start the empirical-Bayes procedure.

| name | meaning | units | bounds | prior mean | prior precision |
|---|---|---|---|---|---|
| `b_z` | initial intercept of the timed location: log median of the timed component at zero history | log s | $[\log 0.03, \log 8]$ | $\log 0.7$ | 0.5 |
| `w_z_tau1` | weight of the previous log lick time on $z$ | log s per log s | $[-2, 2]$ | 0 | 2 |
| `w_z_R1` | weight of the previous reward on $z$ | log s | $[-3, 3]$ | 0 | 2 |
| `alpha_z` | learning rate of the timed location (`pg`, `stepq`, `shift`, `qmax`) | | $[0, 1]$ | 0.01 | 10 |
| `alpha_up` | learning rate of the threshold rule after an omission (after both outcomes when `tieRates`) | | $[0, 1]$ | 0.05 | 5 |
| `alpha_down` | learning rate of the threshold rule after a reward (`tieRates` false) | | $[0, 1]$ | 0.05 | 5 |
| `m_z` | margin between the timed location and the delay estimate | log s | $[-1, 1.5]$ | 0.2 | 1 |
| `b_logr` | log rate of the exponential component | log(1/s) | $[\log 0.02, \log 50]$ | 0 | 0.5 |
| `b_ell` | logit of the weight of the early component | | $[-7, 4]$ | $-1$ | 1 |
| `w_logr_tau1`, `w_logr_R1`, `w_ell_tau1`, `w_ell_R1` | history weights of the early channels | channel units per regressor unit | $[-2, 2]$ (tau), $[-3, 3]$ (R) | 0 | 2 |
| `alpha_early` | learning rate shared by the early channels | | $[0, 1]$ | 0.01 | 10 |
| `sigma` | SD of log lick time in the timed component | log s | $[0.02, 3]$ | 0.3 | 5 |
| `b_z1`, `s1` | log median and width of the early log-normal (`lnmix2`) | log s | $[\log 0.02, \log 8]$, $[0.02, 3]$ | $\log 0.3$, 1.0 | 0.5, 2 |
| `alpha_w` | learning rate of the history weights (`wRule`) | | $[0, 1]$ | 0.01 | 10 |
| `w_z_tauR` | weight of $\log\tau_{t-1} r_{t-1}$ on $z$ | log s per log s | $[-3, 3]$ | 0 | 2 |
| `w_lsig_tau<k>`, `w_lsig_R<k>` | history weights of $\log\sigma$ | | $[-1, 1]$, $[-2, 2]$ | 0 | 2 |
| `alpha_v`, `gamma` | critic rate and discount (`td`) | | $[0, 1]$ | 0.01, 0.8 | 10, 10 |
| `alpha_q` | rate of the action-value weights (`q`) | | $[0, 1]$ | 0.05 | 5 |
| `lambda_s`, `c_sz`, `c_spi`, `c_ssig` | post-reward state: decay and weights on $z$, $\ell$, $\log\sigma$ | | $[0, 0.98]$, $[-2, 2]$, $[-3, 3]$, $[-2, 2]$ | 0.5, 0, 0, 0 | 1 |
| `lambda_b`, `eps_b` | forgetting and lapse of the `bayes` rule | | $[0.5, 0.999]$, $[0.005, 0.4]$ | 0.9, 0.05 | 1, 5 |

### Fit of one session

`ttFitSession` minimises the negative log posterior

$$-\sum_{t=1}^{n} \log p(\tau_t \mid \theta) + \tfrac{1}{2} \sum_i w_i (\theta_i - \mu_i)^2$$

within the bounds with `fmincon` (SQP, `ScaleProblem` true, at most 6000 function evaluations,
optimality tolerance $10^{-4}$, step tolerance $10^{-6}$). The starts are, in order, a start from
the lick times (`b_z` the median of the log lick times above their median, `b_logr` $=
\log(1/\bar\tau)$, `b_ell` $= \mathrm{logit}\,0.2$, `sigma` $= \max(0.7\,\mathrm{SD}(\log\tau),
0.05)$, learning rates 0.005, threshold rates 0.05, history weights 0), the prior mean, and random
points uniform within the bounds (learning rates uniform in $[0, 0.05]$, random stream seed 0).
`nStarts` 1 uses the first start only. The start with the smallest objective is kept. `ttForward`
then runs the model through the session with the fitted parameters and returns the per-trial
quantities.

`ttFitSessionAll` fits each policy model with the default prior of `ttPrior` and `nStarts` 3.

### Fit of several sessions: empirical Bayes

`ttFitAnimalAll` calls `ttFitAnimal` for each policy model. The prior $(\mu, w)$ is estimated from
the animal's sessions:

1. Start from the default prior of `ttPrior`.
2. Fit every session with one start under the current prior.
3. Compute the across-session mean $\bar\theta$ and variance $v$ (at least $10^{-4}$) of each
   parameter, and $w^{\mathrm{raw}} = \mathrm{clip}(3 / v, 0.5, 100)$.
4. Update $\mu \leftarrow 0.7\,\mu + 0.3\,\bar\theta$ (clipped to the bounds) and
   $w \leftarrow 0.7\,w + 0.3\,w^{\mathrm{raw}}$.
5. Repeat from step 2 at most `ebIter` times (default 8), and stop earlier when the change of $w$
   has norm below $10^{-3}$.

Each session is then fitted with `nStarts` starts (default 3) under the final prior. Sessions with
fewer than `minTrials` fitted trials (default 50) are excluded from the procedure and receive no
policy fit. When fewer than two sessions remain, each is fitted under the default prior. Sessions
are fitted in parallel when a parallel pool is open, and no pool is started. The final prior is
returned in `R.prior`.

### Per-trial quantities

`wrapRL` runs `ttForward` with the fitted parameters through the fitted trials and returns one row
per fitted trial. In the trial table each column is prefixed `rl_<label>_`.

| column | definition | units | defined |
|---|---|---|---|
| `timedMedian` | $e^{u_z(t)}$, median of the timed component | s | before the trial |
| `uz` | $u_z(t)$, timed location with history terms | log s | before the trial |
| `est` | intercept of the timed location before the trial, minus `m_z` when the model has a margin. For the threshold rule this is the delay estimate $B_t$. `NaN` for `bayes` | log s | before the trial |
| `piEarly` | $\pi_t$, weight of the early component (`NaN` for `ln`) | | before the trial |
| `predMedian` | median of the policy $p(\tau_t)$ | s | before the trial |
| `rho` | $\bar r_{t-1}$, reward rate before the trial | | before the trial |
| `resp` | responsibility of the early component given the lick | | after the lick |
| `surprise` | $\log\tau_t - E[\log\tau]$ under the policy of trial $t$ | log s | after the lick |
| `logLik` | $\log p(\tau_t)$ | log(1/s) | after the lick |
| `delta` | $\delta_t$, learning signal of the trial | | after the outcome |
| `step` | $\Delta_t$, move of the timed intercept after the trial (0 during warmup and for models without learning) | log s | after the outcome |

A value defined before the trial is computed from the fitted parameters and the earlier fitted
trials of the session. The parameters themselves are fitted to all fitted trials of the session. For
the `bayes` rule `step` holds $u_z(t) - u_z(t-1)$, the change into trial $t$.

### Evaluation tools

| function | content |
|---|---|
| `ttHeldOut(D, outDir)` | per session, parameters fitted on the first 70 % of the trials under the animal's empirical-Bayes prior. The forward pass runs through the whole session and the last 30 % are scored: mean log-likelihood per trial (`ll`), $R^2$ and correlation of the predicted mean log lick time with the observed one (`R2log`, `rLog`), median absolute errors (`maeLog`, `mae`), coverage of the 10-90 % interval (`cover80`) and KS distance of the probability integral transform (`ks`). Benchmarks: training median (`train_*`) and running median of the previous 20 licks (`run20_*`), each with a log-normal of the training width. Ceiling (`ceil_*`): the same scores on sessions simulated from the training fit. Optional shuffled-order null (`shuf_*`) |
| `ttCompare(outDir)` | in-sample and held-out summaries by phase, and paired within-session contrasts against a reference model with a sign-rank p |
| `ttUpdateTest(outDir)` | per session, Spearman correlation between the model's predicted shift of the timed location, $u_z(t+1) - u_z(t)$, and the position of the next lick relative to the current location, $\log\tau_{t+1} - u_z(t)$, on trials whose next lick has early responsibility below 0.5, with a within-session permutation null |
| `ttRecovery(D, outDir)` | sessions simulated from known parameters on recorded delay schedules, refitted, true against fitted values |
| `ttGradCheck` | analytic scores against finite differences, normalisation, CDF and median, and identity of the channel values between `ttSimulate` and `ttForward` |

## Dynamic regression

### Description

The dynamic regression predicts each lick time from the earlier trials of the same session. The
typical lick time of the session (the bias) drifts slowly as a random walk, and each lick is also
pushed by the lick times and outcomes of the previous two trials through constant weights. In the
two-component model a fraction of licks comes from an exponential component that follows neither
the drift nor the history. Given the model settings, every prediction uses the earlier trials of
the session only.

### Two components: log-normal + exponential (`"TR2_mix"`)

Let $y_t = \log \tau_t$ and $\tilde r_t = 2 r_t - 1$ (1 for a reward, $-1$ otherwise). The design
row is

$$x_t = \left(1,\ \frac{\log\tau_{t-1} - m_1}{s_1},\ \frac{\tilde r_{t-1} - m_2}{s_2},\ \frac{\log\tau_{t-2} - m_3}{s_3},\ \frac{\tilde r_{t-2} - m_4}{s_4}\right)$$

with the means $m_j$ and SDs $s_j$ of the regressors over the fitting trials, so that $x_t^\top b_t$
at average history equals the bias coefficient. With probability $1 - w$ the lick comes from the
log-normal component, $y_t = x_t^\top b_t + e_t$ with $e_t \sim N(0, s^2)$. With probability $w$ it
comes from the exponential component, $\tau_t \sim \mathrm{Exp}(\lambda)$. The coefficients follow

$$b_t = b_{t-1} + \omega_t, \quad \omega_t \sim N(0, s^2 \operatorname{diag}(v)), \quad b_0 \sim N(b^{(0)}, s^2 \operatorname{diag}(p_0)),$$

with $v = (v_{\mathrm{bias}}, 0, 0, 0, 0)$. Only the bias drifts, and the history coefficients are
constant within the session. $p_0 = (p_{0,\mathrm{bias}}, p_{0,\mathrm{hist}}, \dots,
p_{0,\mathrm{hist}})$.

After each trial the posterior of $b_t$ is a two-term mixture. `ttKalmanMix` replaces it by the
normal distribution with the same mean and covariance (assumed-density filtering, Harrison and
Stevens, 1976). With $P$ the coefficient covariance in units of $s^2$ after the random-walk step,
$f_t = x_t^\top P x_t + 1$, $e_t = y_t - x_t^\top b$, $g = P x_t / f_t$ and $q_t$ the posterior
probability of the log-normal component,

$$b \leftarrow b + q_t g e_t, \qquad P \leftarrow P - q_t g x_t^\top P + q_t (1 - q_t) (g e_t)(g e_t)^\top / s^2 .$$

The predictive density of trial $t$ is $(1 - w)\,\mathrm{LN}(\tau; x_t^\top b_{t|t-1},
\sqrt{s^2 f_t}) + w \lambda e^{-\lambda\tau}$, where $b_{t|t-1}$ is the coefficient estimate from
the trials before $t$. The prediction `pred` is the median of this mixture.

### One component: Student t (`"TR2_log_t"`)

The design row and the random walk are those of `"TR2_mix"`, with $y_t = x_t^\top b_t + e_t$ and
$e_t$ Student t with $\nu$ degrees of freedom and scale $s$. `ttKalmanT` writes the t distribution
as a normal with variance $s^2/\omega_t$ and a gamma-distributed weight, replaces the weight by its
expectation given the prediction error, $\omega_t = (\nu + 1) / (\nu + e_t^2 / (s^2 f_t))$, and
updates the coefficients with observation variance $s^2/\omega_t$ (Meinhold and Singpurwalla,
1989). A trial far from the prediction receives a small weight and moves the coefficients little.
The filter is approximate. The predictive density of $\log\tau_t$ is Student t with scale
$\sqrt{s^2 f_t}$, and `pred` is $\exp(x_t^\top b_{t|t-1})$.

### Settings

| name in `R.params` | meaning | units | search range |
|---|---|---|---|
| `p0Bias` | prior variance of the starting bias, relative to $s^2$ | | $\log p_0 \in [-12, 6]$ |
| `p0Hist` | prior variance of the starting history coefficients, relative to $s^2$ (equal to `p0Bias` for one-component models) | | $\log p_0 \in [-12, 6]$ |
| `vBias` | variance of the per-trial step of the bias, relative to $s^2$ | | $\log v \in [-25, 2]$ |
| `s2` | $s^2$, noise variance of the log-normal component (squared scale of the t distribution) | (log s)² | $\log s^2 \in [\log \hat s^2 - 8, \log \hat s^2 + 3]$ |
| `nu` | degrees of freedom (`Inf` for the two-component model) | | $\nu = 2 + e^{a}$, $a \in [\log 0.5, \log 60]$ |
| `wExp` | weight $w$ of the exponential component | | $\mathrm{logit}\, w \in [-7, 3]$, then clipped to $[10^{-4}, 0.95]$ |
| `rateExp` | rate $\lambda$ of the exponential component | 1/s | $\log\lambda \in [\log 0.02, \log 20]$ |

$\hat s^2$ is the residual variance of the least-squares fit on the pooled fitting trials. The
starting coefficients $b^{(0)}$ and the regressor means and SDs are stored in `settingsJson` and in
`R.reg(k).settings.info`.

### Fit of the settings

The settings maximise the sum over the fitting sessions of the log one-step-ahead predictive
density, which is the marginal likelihood of the filter. The optimiser is `fminsearch` with
`TolX` and `TolFun` $10^{-3}$.

- `"TR2_mix"`: $b^{(0)}$ from least squares on the pooled fitting trials. Two starts with
  $p_{0,\mathrm{bias}} = 1$, $p_{0,\mathrm{hist}} = 0.1$, $v_{\mathrm{bias}} = 10^{-2}$ or
  $10^{-4}$, $s^2 = 0.5\,\hat s^2$, $w = 0.1$ or $0.3$ and $\lambda = 1/\bar\tau$, each with at most
  $300 \times$ (number of settings) evaluations. The objective carries the penalty
  $\tfrac12 (\log p_{0,\mathrm{bias}}/3)^2 + \tfrac12 ((\log v_{\mathrm{bias}} - \log
  10^{-3})/3)^2$. After the two starts, $b^{(0)}$ is refitted by weighted least squares with the
  posterior probabilities $q_t$ of the log-normal component, and the settings are refitted from the
  better start.
- `"TR2_log_t"`: $b^{(0)}$ from least squares. Two starts with $p_0 = 0.1$,
  $v_{\mathrm{bias}} = 10^{-2}$ or $10^{-4}$, $s^2 = 0.6\,\hat s^2$ and $\nu = 5$, each with at most
  $400 \times$ (number of settings) evaluations. No penalty.

The design rows of a session are its fitted trials $\max(4, L + 1)$ to $n$, with $L$ the number of
lags, so the first three fitted trials receive no prediction.

### Settings for one session and for several sessions

`ttRegFitSessions` has three modes (`'settings'`):

| mode | settings fitted on | applied to |
|---|---|---|
| `"self"` | the session itself: all its trials (`selfTrials` `"all"`, default) or its trials before the last 30 % (`"first70"`) | the same session |
| `"crossfold"` | within a group, the sessions in `sessionIndex` order are split into two folds by alternating order, and settings are fitted on the sessions of one fold | the sessions of the other fold |
| `"auto"` | `"crossfold"` for groups with two or more sessions, `"self"` otherwise | |

`ttFitSessionAll` uses `"self"` with all trials of the session. `ttFitAnimalAll` uses
`'regSettings'` (default `"auto"`) with one group per phase. Within a phase with two or more
sessions the settings of each session come from the other fold of that phase, and a phase with one
session uses `"self"`. The mode of each session is reported in `reg_<label>_settingsMode`. In every
mode the prediction of trial $t$ uses the trials before $t$ only. In `"self"` mode the settings are
fitted on all trials of the session.

### Other specifications

`ttRegModel(name, ...)` builds a specification. Names have the form
`<regressors><lags>_<scale>_<noise>` or `<regressors><lags>_mix`. Regressors are letters from `T`
(previous lick time, log s on the log scale), `R` (previous reward, 1 or $-1$) and `I`
($T \times R$), or `none` (bias only). `scale` is `log` (log lick time) or `sec` (lick time in s),
and `noise` is `gauss`, `t` or `laplace`. Options:

| option | values |
|---|---|
| `'which'` | coefficients that follow a random walk: `"bias"` (default), `"all"`, `"hist"`, `"none"` (all constant, recursive least squares from the starting coefficients) |
| `'mix'` | two-component model: `"const"` (default, $w$ and $\lambda$ constant), `"online"` ($w$ and $\lambda$ updated within the session from the earlier trials with fitted prior counts `nW`, `nR`), `"hist"` ($\mathrm{logit}\, w_t$ linear in the design row and the long-delay block indicator) |
| `'drive'` | added regressors with constant coefficients built from all earlier outcomes of the session: `"cumR"`, `"cumR2"`, `"leak5"`, `"leak20"`, `"leak50"` |
| `'block'` | one-component models: separate bias (`"bias"`) or bias and history coefficients (`"all"`) for the short and long delay of a two-delay session |
| `'centre'` | true (default) centres and scales the regressors, false scales only |

### Per-trial quantities

In the trial table each column is prefixed `reg_<label>_`.

| column | definition | units | defined |
|---|---|---|---|
| `pred` | median of the predictive distribution of trial $t$ from earlier trials | s | before the trial |
| `bias` | bias coefficient before the trial as a lick time, $\exp(\text{bias})$ on the log scale: the median of timed licks at average history | s | before the trial |
| `biasLog` | bias coefficient before the trial | log s | before the trial |
| `w` | weight of the exponential component before the trial (constant within the session for `mix` `"const"`, 0 for one-component models) | | before the trial |
| `err` | $\log\tau_t - \log \mathrm{pred}_t$ | log s | after the lick |
| `qExp` | posterior probability of the exponential component given the lick (0 for one-component models) | | after the lick |
| `logLik` | log predictive density of $\tau_t$ | log(1/s) | after the lick |
| `biasStep` | bias after the trial minus bias before the trial | log s | after the outcome |

`ttRegFitSessions` also returns `predMean`, `predVar`, `predTimed`, `rate`, `biasPost`, `longBlock`
and the coefficient matrix `coef` per trial, and per session the scores on design rows 21 to $n$
(`ll`, `mae`, `r`, `rLog`, `r2`) and on the last 30 % of the trials (`ll30`, `mae30`, `rLog30`).

## Static regressions

`ttStaticRegSession(B)` fits one set of coefficients per model to one session and holds it fixed
for all trials. Design rows are trials 4 to $n$, and reward enters as 1 or $-1$.

| model | equation | fit | prediction |
|---|---|---|---|
| `yang` | $\tau_t = c + a_1\tau_{t-1} + a_2\tau_{t-1}\tilde r_{t-1} + a_3\tau_{t-2} + a_4\tau_{t-2}\tilde r_{t-2} + e_t$ (the form of Yang et al., 2025) | least squares, normal density with the residual SD | fitted value (s) |
| `log1` | $\log\tau_t = c + a_1\log\tau_{t-1} + a_2\tilde r_{t-1} + a_3\log\tau_{t-2} + a_4\tilde r_{t-2} + e_t$, Student-t noise | maximum likelihood, `fminsearch` from the least-squares fit | exp of the fitted value (median) |
| `log2` | the location of `log1` for a log-normal component mixed with an exponential component (weight $w$, rate $\lambda$) | maximum likelihood, `fminsearch` from $w = 0.1$ and $w = 0.3$ | median of the mixture |

Fit sets: `first70` (trials 4 to $\mathrm{round}(0.7n)$) and `whole` (trials 4 to $n$). Scored
trials: $\max(24, \mathrm{round}(0.7n) + 1)$ to $n$. Scores: `mae30` (s), `rLog30` and `ll30`
(log(1/s)).

`ttHistoryRegression(T, outDir)` fits, per session, $z_t = b_0 + b_1 z_{t-1} + b_2 r_{t-1} +
b_3 z_{t-1} r_{t-1}$ by least squares, with $z$ the log lick time z-scored within the session and
$r$ coded 0 or 1, on all trials and on subsets defined by the component of the current or previous
lick. The null permutes the previous-trial regressors across trials.

## Scores on the last 30 % of the fitted trials

The session wrappers report, per model, `mae30` (median absolute error of the predicted median, s)
and `r30` (Pearson correlation of the predicted median with the lick time in s) on the fitted trials
with `fitIndex` above $\mathrm{round}(0.7 n)$. For the distribution and the policy models the
parameters are fitted on all fitted trials, so these scores are in sample. For the regressions the
predictions are causal, and the settings are fitted on the same session in `"self"` mode and on
other sessions in `"crossfold"` mode. Held-out scores of the policy models are computed by
`ttHeldOut`.

## References

Harrison, P. J. and Stevens, C. F. (1976). Bayesian forecasting. *Journal of the Royal Statistical
Society, Series B* 38, 205-247.

Meinhold, R. J. and Singpurwalla, N. D. (1989). Robustification of Kalman filter models. *Journal
of the American Statistical Association* 84, 479-486.

Pearce, J. M. and Hall, G. (1980). A model for Pavlovian learning: variations in the effectiveness
of conditioned but not of unconditioned stimuli. *Psychological Review* 87, 532-552.
https://doi.org/10.1037/0033-295X.87.6.532

Williams, R. J. (1992). Simple statistical gradient-following algorithms for connectionist
reinforcement learning. *Machine Learning* 8, 229-256. https://doi.org/10.1007/BF00992696

Yang, Z., Inagaki, M., Gerfen, C. R., Fontolan, L. and Inagaki, H. K. (2025). Integrator dynamics
in the cortico-basal ganglia loop for flexible motor timing. *Nature* 649, 1244-1253.
https://doi.org/10.1038/s41586-025-09778-2
