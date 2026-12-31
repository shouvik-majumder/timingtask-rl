# ttgru

Recurrent-network model of first-lick times in the self-timed licking task, in Python. A gated
recurrent unit (GRU) runs over the trials of a session from a zero state and returns, for every
trial, a predictive distribution of the first-lick time: a mixture of six log-normal components and
one exponential component. The network is trained across animals with animal folds, and every
trial is predicted by an ensemble of networks trained without its animal. The network places few
constraints on the form of the dependence on trial history, and its scores serve as a reference
for the models of the MATLAB package. The folder is optional, and no other part of the repository
depends on it.

## Requirements

Python 3.9 or later with the packages of `requirements.txt` (`torch` 2.0 or later, `numpy`,
`pandas`). A CUDA device is used when one is available, and the CPU otherwise.

```
pip install -r requirements.txt
```

## Usage

The trial and session tables are written from a dataset of `ttBuildDataset`:

```matlab
writetable(D.trials, 'trials.csv'); writetable(D.sessions, 'sessions.csv');
```

Training, prediction, and the test are run from this folder:

```
python -m ttgru.train --trials trials.csv --sessions sessions.csv --out outDir
python -m ttgru.predict --trials trials.csv --model outDir --out predictions.csv
python tests/test_small.py
```

`ttgru.train` assigns the animals to five folds and trains, for every fold and each of five seeds,
one network on the animals of the other folds. It then predicts every scored trial with the five
networks of the fold of its animal. `ttgru.predict` applies a trained model to a trial table:
animals of the training table are predicted by the networks of their fold, and other animals by all
networks. `tests/test_small.py` simulates a dataset of 16 animals with 4 sessions of 80 trials each
and runs training and prediction on the CPU in about one minute.

| option of `ttgru.train` | meaning | default |
|---|---|---|
| `--trials` | trial table (CSV) | required |
| `--sessions` | session table (CSV) | none |
| `--out` | output folder | required |
| `--folds` | number of animal folds | 5 |
| `--fold-file` | CSV with columns `animal` and `fold` (from 1) that replaces the random folds | none |
| `--seeds` | seeds, one network per fold and seed | 0 1 2 3 4 |
| `--session-labels` | session index, stage index, and phase as inputs (requires `--sessions`) | off |
| `--no-precue` | before-cue covariates left out of the inputs | off |
| `--hidden` | units of the input layer, the GRU, and the output layer | 128 |
| `--max-epochs` | upper limit of training epochs per network | 100 |
| `--batch-sessions` | sessions per gradient step | 32 |
| `--device` | `cuda` or `cpu` | `cuda` when available |

`ttgru.predict` takes `--trials`, `--sessions`, `--model` (the output folder of `ttgru.train`),
`--out` (the prediction table) and `--device`.

## Model

The inputs $x_t$ of trial $t$ pass through a linear layer with a GELU nonlinearity,
$e_t = \mathrm{GELU}(W x_t + b)$. A one-layer GRU runs over the trials of the session from a zero
state, $h_t = \mathrm{GRU}(e_t, h_{t-1})$. A two-layer perceptron maps $(h_t, e_t)$ to the
parameters of the predictive distribution of the lick time $\tau_t$ (s):

$$p(\tau) = \sum_{k=1}^{K} w_k\,\mathrm{LN}(\tau; \mu_k, \sigma_k) + w_0\,\lambda e^{-\lambda \tau}$$

with $K = 6$ log-normal components, weights from a softmax, $\sigma_k$ at least 0.03 log s and
$\log \lambda$ clipped to $[-4, 4]$. Dropout with probability 0.1 acts on $e_t$ at the GRU input
and on $h_t$ at the GRU output. The state $h_t$ depends on trials 1 to $t - 1$ of the session
through the previous-trial inputs and on the before-cue covariates of trials 1 to $t$. With the
nine before-cue covariates the network has 28 inputs and 138,260 parameters.

## Training

Animals are assigned at random to the folds, or by `--fold-file`. For every fold and every seed one
network is trained on the animals of the other folds. A fraction of 0.15 of these animals, at least
one animal, is held out for validation.

| setting | value |
|---|---|
| loss | mean negative log density of the lick time over the scored trials of the batch |
| batch | 32 whole sessions, padded to a common length |
| optimiser | AdamW, learning rate $2 \times 10^{-3}$, weight decay $10^{-2}$, gradient norm clipped at 1 |
| learning-rate schedule | halved on the third consecutive epoch without improvement of the validation log density |
| stop | 6 consecutive epochs without an improvement above $10^{-4}$, or `--max-epochs` epochs |
| network kept | that of the last epoch that improved the validation log density by more than $10^{-4}$ |

## Inputs

Trial table, one row per trial of every session. Columns read:

| column | meaning | unit |
|---|---|---|
| `animal`, `session` | names | |
| `trialNum` | trial number, unique within the session | |
| `lickTime` | time from the cue to the first lick, `NaN` without a lick | s |
| `outcome` | 0 early lick, 1 reward, 2 no response, 3 no-cue trial, `NaN` for an excluded trial | |
| `rewarded`, `cued` | logical, stored as 1/0 or true/false | |
| `preCue_tSession` | cue onset minus the start of the first trial of the session | s |
| `preCue_cueInterval` | cue onset minus the previous cue onset | s |
| `preCue_nLicks` | licks of the trial before its cue onset | count |
| `preCue_stopLickPeriod` | time from the first entry into the no-lick state before the cue to its end, restarts by licks included | s |
| `preCue_stopLickTimer` | no-lick timer of the trial | s |
| `preCue_sinceLastLick` | cue onset minus the last lick before it | s |
| `preCue_itiLicks` | licks from the first lick after the previous cue onset to the cue onset, that first lick excluded. The interval starts at the previous cue onset when the previous trial had no lick | count |
| `preCue_itiDuration` | duration of that interval | s |
| `preCue_itiLickRate` | `preCue_itiLicks` divided by `preCue_itiDuration` | 1/s |

The nine `preCue_*` columns are the before-cue covariates, known at the cue of the trial. They are
optional, and the columns present in the training table are used. `ttLoadSession` computes them
from Bpod session files.

Session table, one row per session, read with `--session-labels`: `animal`, `session`,
`sessionIndex`, `phase`, `stageIndex`.

Scored trials are the trials with `cued` true, outcome 0 or 1, and a positive lick time. All trials
of the table are steps of the input sequence of their session. The network inputs of trial $t$ are:

- the previous trial of the session: presence of a lick, log lick time, and indicators of the
  outcome (early lick, reward, no response, no-cue trial, other code, excluded trial)
- the position of the trial in the session: an indicator of the first trial, and the log of one
  plus the number of earlier trials
- every before-cue covariate $c$ present in the table, as $\mathrm{sign}(c)\log(1+\lvert c \rvert)$
  clipped to $[-12, 12]$, with an indicator of a missing value
- with `--session-labels`: the log session index, the log stage index, and an indicator per phase

The required delay is not an input in any form. The column `delay` is not read, and no input is
computed from the delay of any trial. The phase and the stage index of the optional session labels
are assigned from the delay schedule of the sessions of the animal. Animal identity, line,
genotype, group, and sex are not inputs. The definition of every input is in the docstring of
`ttgru/data.py`.

## Outputs

Files written to the output folder by `ttgru.train`:

| file | content |
|---|---|
| `predictions.csv` | prediction table, one row per scored trial |
| `scores.csv` | scores of `predictions.csv` over all trials and per fold |
| `folds.csv` | `animal`, `fold` |
| `config.json` | input names, input specification, network sizes, training settings |
| `fold<k>_seed<s>.pt` | network parameters |
| `training.log` | training and validation log density and learning rate per epoch |

Prediction table (`predictions.csv`, and the output of `ttgru.predict`):

| column | meaning | unit | information used |
|---|---|---|---|
| `session`, `trialNum` | key of the trial | | |
| `gru_fold` | fold of the animal, 0 for an animal outside `folds.csv` | | |
| `gru_predMedian` | median of the predictive distribution | s | earlier trials of the session and the before-cue covariates of the trial |
| `gru_logLik` | log predictive density of the lick time | log(1/s) | the lick of the trial |
| `gru_cdf` | predictive probability of a lick time at or below the observed one | | the lick of the trial |

The predictive distribution of a trial is the equal-weight mixture of the distributions of the
networks used. Lick times are clipped to [0.0001, 16] s in `gru_logLik` and `gru_cdf`.

Scores (`scores.csv`):

| column | meaning | unit |
|---|---|---|
| `set` | `all`, or `fold<k>` | |
| `nTrials` | scored trials | |
| `llPerTrial` | mean of `gru_logLik` | log(1/s) |
| `rLogWithin` | Pearson correlation of log `gru_predMedian` with log lick time after subtraction of the session means of both | |
| `mae` | median absolute difference of `gru_predMedian` and the lick time | s |

The scores of `scores.csv` come from predictions of networks that were trained without the animal
of each trial.

The prediction table joins with the per-trial tables of the MATLAB package on `session` and
`trialNum`:

```matlab
P = readtable(fullfile(outDir, 'predictions.csv'), 'TextType', 'string');
T = outerjoin(R.trials, P, 'Keys', {'session', 'trialNum'}, 'MergeKeys', true, 'Type', 'left');
```
