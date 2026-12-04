# timingtask-rl

MATLAB models of first-lick times in the self-timed licking task (Yang et al., 2025, Majumder et
al., 2026). A head-fixed mouse hears a cue and licks. The first lick after the cue is rewarded when
it comes at or after a required delay. The lick time of a trial is the time from the cue to the
first lick (s). Training runs through cue association, delay training (the delay increases), a
fixed delay, and switching between two delays in blocks. The package fits
the lick times of each session with a lick-time distribution, reinforcement-learning policy models
and dynamic regressions on trial history, and returns per-trial model quantities for joining with
neural recordings. A gymnasium implementation of the task for training artificial agents is at
[shouvik-majumder/timingtask](https://github.com/shouvik-majumder/timingtask).

## Contents

- Lick-time distributions: ten families with positive support, focused on a log-normal timed
  component mixed with an exponential early component, fitted per session and per delay block.
- Policy models: a trial-by-trial policy whose timed median follows the previous trial and a
  learning rule (static, history, policy gradient, unsigned error, threshold tracking), fitted by
  maximum a posteriori with an empirical-Bayes prior over sessions.
- Dynamic regressions: lick time on the previous two lick times and outcomes with a bias that drifts
  within the session, filtered causally (log-normal + exponential or Student-t noise).
- Session wrappers that run all branches on one session or one animal and write one table row per
  trial. Documentation: [docs/models.md](docs/models.md) (model definitions and fitting),
  [docs/outputs.md](docs/outputs.md) (files and columns), [docs/neural-data.md](docs/neural-data.md)
  (joining with photometry, spiking and imaging data).

## Installation

MATLAB R2022a or later with the Optimization Toolbox (`fmincon`, `fminunc`) and the Statistics and
Machine Learning Toolbox (`gamfit`, `wblfit`, `fitgmdist`, `signrank`, `tiedrank`). The Parallel
Computing Toolbox is used when a parallel pool is open. No pool is started by the wrappers.

```
git clone git@github.com:shouvik-majumder/timingtask-rl.git
```

```matlab
cd timingtask-rl
ttSetup                              % adds src/* to the path
addpath tests, run_tests             % consistency and round-trip tests
```

## Usage

### Input

A session is read from a Bpod session file (variable `SessionData`, file name
`<animal>_<protocol>_<yyyymmdd>_<HHMMSS>.mat`) or from the laboratory's processed session file
(variable `S`, file name `<animal>_<yymmdd>_<HHMMSS>.mat`). `ttLoadSession` returns one row per trial
with `trialNum`, `bpodTrial`, `lickTime` (s), `outcome` (0 early lick, 1 reward, 2 no response,
3 no-cue trial), `rewarded`, `delay` (s), `cued` and `noCue`. Models are fitted to the cued trials:
outcome 0 or 1 with a first lick after the cue and a defined delay. A trial table with at least
`lickTime`, or a structure with fields `tau` (s) and `R` (0/1), is also accepted.

### One session

```matlab
ttSetup
R = ttFitSessionAll('D:\data\M01\M01_TimingTask_20250221_155134.mat', 'outDir', 'D:\fits\M01', 'plot', true);
R.trials          % one row per trial: behaviour and the quantities of every model
R.fits            % one row per fit: log-likelihood, BIC, scores on the last 30 % of the fitted trials
```

Options: `'dropFirst', 50` removes the first 50 trials of the session before fitting.
`'policyModels'` and `'regModels'` replace the default models, `'distFamily'` the distribution
family. The policy models are fitted under the default prior of `ttPrior`, and the regression
settings on the session itself.

### One animal

```matlab
R = ttFitAnimalAll('D:\data', 'M01', 'outDir', 'D:\fits\M01', 'plot', true, ...
                   'buildOptions', {'pattern', fullfile('*', 'Session Data', '*.mat')});
R.summary         % one row per session
R.trials          % the per-trial tables of all sessions
```

The first argument is a folder with one subfolder per animal. The `'pattern'` above reads Bpod files
in `<animal>/<protocol>/Session Data/`. Without it, `ttBuildDataset` reads the `.mat` files directly
in `<animal>/`. Sessions with fewer than 50 cued trials are not loaded (`ttBuildDataset` option
`'minTrials'`). A dataset built beforehand by `ttBuildDataset` can be passed in place of the folder.
The policy models are fitted with an empirical-Bayes prior over the animal's sessions. The
regression settings of a session are fitted on the other sessions of its training phase (two folds
by alternating order) when the phase has two or more sessions, and on the session itself otherwise.

### Examples

| script | content |
|---|---|
| `examples/example_fit_session.m` | `ttFitSessionAll` on a simulated session with two delays |
| `examples/example_fit_animal.m` | `ttFitAnimalAll` on a simulated animal with four sessions |
| `examples/example_join_neural.m` | join of fit tables with a simulated per-trial neural table, alignment check, within-session partial correlation with a circular-shift null, hierarchical bootstrap |
| `examples/example_session.m` | the core policy models on the recorded session `data/example_session.mat` |
| `examples/example_simulated.m` | across-animal pipeline on simulated animals: distribution comparison, policy fits, held-out evaluation, group comparison |
| `examples/example_dataset.m` | template of the across-animal pipeline for a folder of recorded sessions |

### Across animals

```matlab
D = ttBuildDataset(root, animals, 'groups', G);             % G: table with columns animal, group
ttDistCV(D, outDir); ttDistSummary(outDir);                  % distribution comparison
ttFitAll(D, ttModelSet('core'), outDir);                     % policy models per animal
ttHeldOut(D, outDir); C = ttCompare(outDir);                 % held-out scores and contrasts
P = ttParamTable(outDir, 'lnexp_ThistoryLearn_Efixed_Rthreshold');
G = ttGroupCompare(P, 'alpha_up', 'A', 'B', 'by', 'phase', 'transform', @log10);
```

`ttGroupCompare` reports the difference of per-animal medians between two groups with a
hierarchical bootstrap interval (animals, then sessions) and a permutation p value over animal
labels.

## Outputs

| output | content |
|---|---|
| `<session>_fits.mat` | variable `R`: per-trial table, per-fit table, parameter table, fitted distributions, policy parameters, regression settings, options |
| `<session>_trials.csv` | per-trial table, one row per trial of the session keyed by `session` and `trialNum`, with `bpodTrial`. Columns `dist_*` (distribution), `rl_<label>_*` (policy models) and `reg_<label>_*` (regressions), `NaN` on trials that are not fitted |
| `<animal>_summary.csv`, `<animal>_summary.mat` | per-session table of `ttFitAnimalAll`: stage, phase, trial counts, distribution summaries, log-likelihood per trial and scores on the last 30 % of the fitted trials per model, regression settings mode |
| `<session>_dist.png`, `_rl.png`, `_reg.png`, `_summary.png` | lick times with the required delay and the model quantities, fitted densities, predicted against observed lick times |

Every column is defined in [docs/outputs.md](docs/outputs.md), including whether it is computed
before the trial or from the trial's own lick and outcome.

## Package layout

| folder | content |
|---|---|
| `src/data` | session loading (`ttLoadSession`), dataset building, stage classification, phase assignment, simulated datasets |
| `src/dist` | lick-time distribution families and their cross-validated comparison |
| `src/policy` | policy models, forward pass, simulation, MAP and empirical-Bayes fitting, held-out evaluation, update test, parameter recovery |
| `src/regression` | dynamic regressions (Kalman filters, settings fitting) and static regressions |
| `src/wrappers` | `ttFitSessionAll`, `ttFitAnimalAll` and their private helpers |
| `src/groups` | per-session parameter tables, group trajectories, group comparison |
| `src/plots` | session and distribution figures |
| `examples` | example scripts |
| `tests` | `run_tests.m` |
| `data` | `example_session.mat`, one de-identified recorded session |
| `docs` | model definitions, output columns, joining with neural data |

## References

Yang, Z., Inagaki, M., Gerfen, C. R., Fontolan, L. and Inagaki, H. K. (2025). Integrator dynamics
in the cortico-basal ganglia loop for flexible motor timing. *Nature* 649, 1244-1253.
https://doi.org/10.1038/s41586-025-09778-2

Majumder, S., Hirokawa, K., Yang, Z., Jain, A., Paletzki, R., Gerfen, C. R., Fontolan, L.,
Romani, S., Yasuda, R. and Inagaki, H. K. (2026). Complementary roles of cell-type-specific
plasticity in shaping neocortical dynamics for learning action timing. *Nature Communications* 17,
8353. https://doi.org/10.1038/s41467-026-74869-1

Roshgadol, J., Chouinard, J. A., Majumder, S., Scott, E. L., et al. Sensitive dLight3 for imaging
broad-spectrum dopamine events across brain regions. Preprint, PMC12393496.

Williams, R. J. (1992). Simple statistical gradient-following algorithms for connectionist
reinforcement learning. *Machine Learning* 8, 229-256. https://doi.org/10.1007/BF00992696

Pearce, J. M. and Hall, G. (1980). A model for Pavlovian learning: variations in the effectiveness
of conditioned but not of unconditioned stimuli. *Psychological Review* 87, 532-552.
https://doi.org/10.1037/0033-295X.87.6.532

## License

MIT, see `LICENSE`.
