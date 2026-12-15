# ttgru

Recurrent-network model of first-lick times in the self-timed licking task, in Python. A gated
recurrent unit (GRU) runs over the trials of a session from a zero state and returns, for every
trial, a predictive distribution of the first-lick time: a mixture of six log-normal components and
one exponential component. The network is trained across animals with animal folds, and every trial
is predicted by an ensemble of networks trained without its animal. The model is a flexible
reference for the lick-time models of the MATLAB package. The folder is optional, and no other part
of the repository depends on it.

## Requirements

Python 3.9 or later with the packages of `requirements.txt` (`torch`, `numpy`, `pandas`). A CUDA
device is used when one is available, and the CPU otherwise.

## Usage

The trial and session tables are written from a dataset of `ttBuildDataset`:

```matlab
writetable(D.trials, 'trials.csv'); writetable(D.sessions, 'sessions.csv');
```

Training, prediction and the test are run from this folder:

```
python -m ttgru.train --trials trials.csv --sessions sessions.csv --out outDir
python -m ttgru.predict --trials trials.csv --model outDir --out predictions.csv
python tests/test_small.py
```

`ttgru.train` deals the animals to five folds and trains, for every fold and each of five seeds, one
network on the animals of the other folds. It then predicts every scored trial with the five
networks of its animal's fold. `ttgru.predict` applies a trained model to a trial table: animals of
the training table are predicted by the networks of their fold, and other animals by all networks.
`tests/test_small.py` simulates a small dataset and runs training and prediction on the CPU.

| option of `ttgru.train` | meaning | default |
|---|---|---|
| `--folds` | number of animal folds | 5 |
| `--fold-file` | CSV with columns `animal` and `fold` (from 1) that replaces the random folds | |
| `--seeds` | seeds, one network per fold and seed | 0 1 2 3 4 |
| `--session-labels` | session index, stage index and phase as inputs (requires `--sessions`) | off |
| `--no-precue` | before-cue covariates not used as inputs | off |
| `--hidden` | units of the input layer, the GRU and the output layer | 128 |
| `--max-epochs` | upper limit of training epochs per network | 100 |
| `--batch-sessions` | sessions per gradient step | 32 |
| `--device` | `cuda` or `cpu` | `cuda` when available |

The training procedure is described in the docstring of `ttgru/train.py`, the network and the
mixture in `ttgru/model.py`.

## Inputs

Trial table, one row per trial of every session. Columns read:

| column | meaning | units |
|---|---|---|
| `animal`, `session` | names | |
| `trialNum` | trial number, unique within the session | |
| `lickTime` | time from the cue to the first lick, `NaN` without a lick | s |
| `outcome` | 0 early lick, 1 reward, 2 no response, 3 no-cue trial, `NaN` for an excluded trial | |
| `rewarded`, `cued` | logical, stored as 1/0 or true/false | |
| `preCue_tSession` | cue onset minus the start of the first trial of the session | s |
| `preCue_cueInterval` | cue onset minus the previous cue onset | s |
| `preCue_nLicks` | licks of the trial before its cue onset | |
| `preCue_stopLickPeriod` | first entry into the no-lick period before the cue to its end, restarts by licks included | s |
| `preCue_stopLickTimer` | no-lick timer of the trial | s |
| `preCue_sinceLastLick` | cue onset minus the last lick before it | s |
| `preCue_itiLicks` | licks from the first lick after the previous cue onset (the previous cue onset when that trial had no lick) to the cue onset, that first lick excluded | |
| `preCue_itiDuration` | duration of that interval | s |
| `preCue_itiLickRate` | `preCue_itiLicks / preCue_itiDuration` | 1/s |

The nine `preCue_*` columns are before-cue covariates, known at the cue of the trial. They are
optional, and the columns present in the training table are used. `ttLoadSession` computes them
from Bpod session files.

Session table, one row per session, read with `--session-labels`: `animal`, `session`,
`sessionIndex`, `phase`, `stageIndex`.

Scored trials are the trials with `cued` true, outcome 0 or 1 and a positive lick time. All trials
of the table are steps of the input sequence of their session. The network inputs of trial $t$ are:

- the previous trial of the session: presence of a lick, log lick time, and indicators of the
  outcome (early lick, reward, no response, no-cue trial, other code, excluded trial)
- the position of the trial in the session: an indicator of the first trial, and the log of one
  plus the number of earlier trials
- every before-cue covariate present in the table, as $\mathrm{sign}(v)\log(1+|v|)$ with an
  indicator of a missing value
- with `--session-labels`: the log session index, the log stage index and an indicator per phase

The required delay is not an input in any form. The column `delay` is not read, and no input is
computed from the delay of any trial. The phase and the stage index of the optional session labels
are assigned from the delay schedule of the animal's sessions. Animal identity, line, genotype,
group and sex are not inputs. The exact definition of every input is in the docstring of
`ttgru/data.py`.

## Outputs

Files written to `outDir` by `ttgru.train`:

| file | content |
|---|---|
| `predictions.csv` | prediction table, one row per scored trial |
| `scores.csv` | scores of `predictions.csv` over all trials and per fold |
| `folds.csv` | `animal`, `fold` |
| `config.json` | input names, input specification, network sizes, training settings |
| `fold<k>_seed<s>.pt` | network parameters |
| `training.log` | training and validation log density and learning rate per epoch |

Prediction table (`predictions.csv`, and the output of `ttgru.predict`):

| column | meaning | units | defined |
|---|---|---|---|
| `session`, `trialNum` | key of the trial | | |
| `gru_fold` | fold of the animal, 0 for an animal outside `folds.csv` | | |
| `gru_predMedian` | median of the predictive distribution | s | before the trial |
| `gru_logLik` | log predictive density of the lick time | log(1/s) | after the lick |
| `gru_cdf` | predictive probability of a lick time at or below the observed one | | after the lick |

The predictive distribution of a trial is the equal-weight mixture of the distributions of the
networks used. `gru_predMedian` uses the earlier trials of the session and the before-cue
covariates of the trial. Lick times are clipped to [0.0001, 16] s in `gru_logLik` and `gru_cdf`.

Scores (`scores.csv`):

| column | meaning | units |
|---|---|---|
| `set` | `all`, or `fold<k>` | |
| `nTrials` | scored trials | |
| `llPerTrial` | mean of `gru_logLik` | log(1/s) |
| `rLogWithin` | Pearson correlation of log `gru_predMedian` with log lick time after subtracting the session means of both | |
| `mae` | median absolute difference of `gru_predMedian` and the lick time | s |

The prediction table joins with the per-trial tables of the MATLAB package on `session` and
`trialNum`:

```matlab
P = readtable(fullfile(outDir, 'predictions.csv'), 'TextType', 'string');
T = outerjoin(R.trials, P, 'Keys', {'session', 'trialNum'}, 'MergeKeys', true, 'Type', 'left');
```
