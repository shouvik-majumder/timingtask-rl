"""Training and prediction on a small simulated dataset (CPU).

    python tests/test_small.py

The simulated lick times follow a slowly varying log median per session, shifted by one before-cue
covariate, with a fraction of early licks from an exponential distribution. The tests run
ttgru.train and ttgru.predict from their command-line entries and check the files written, the
prediction table, the held-out log density against a single log-normal distribution, the agreement
of ttgru.predict with the predictions of ttgru.train, and that the prediction of a trial is
unchanged by later trials, by its own lick time, and by the delay column.
"""
import os
import sys
import tempfile
import time

import numpy as np
import pandas as pd
import torch

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from ttgru import predict, train  # noqa: E402

torch.set_num_threads(1)  # the tensors of the test are small, and further threads add overhead

COLUMNS = ["session", "trialNum", "gru_fold", "gru_predMedian", "gru_logLik", "gru_cdf"]


def simulate(n_animals=16, n_sessions=4, n_trials=80, seed=0):
    """Trial and session tables in the format written by MATLAB writetable."""
    rng = np.random.default_rng(seed)
    trials, sessions = [], []
    for a in range(n_animals):
        animal, offset = f"S{a + 1:02d}", rng.normal(0, 0.3)
        for s in range(n_sessions):
            session = f"{animal}_2501{s + 1:02d}_100000"
            delay = rng.choice([0.5, 1.0, 1.5])
            z = np.empty(n_trials)
            z[0] = rng.normal(0, 0.3)
            for t in range(1, n_trials):
                z[t] = 0.95 * z[t - 1] + rng.normal(0, 0.1)
            since = np.exp(rng.normal(1.0, 0.6, n_trials))
            lick = np.exp(np.log(delay) + offset + z - 0.6 * (np.log1p(since) - 1.3) + rng.normal(0, 0.2, n_trials))
            early = rng.random(n_trials) < 0.15
            lick[early] = rng.exponential(0.25, early.sum())
            outcome = (lick >= delay).astype(float)
            kind = rng.random(n_trials)
            outcome[kind < 0.05] = 2                      # no response
            lick[kind < 0.05] = np.nan
            outcome[(kind >= 0.05) & (kind < 0.10)] = 3   # no-cue trial, lick time kept
            outcome[(kind >= 0.10) & (kind < 0.12)] = np.nan
            cued = np.isin(outcome, [0, 1])
            trials.append(pd.DataFrame({
                "animal": animal, "session": session, "trialNum": np.arange(1, n_trials + 1), "lickTime": lick,
                "outcome": outcome, "rewarded": (outcome == 1).astype(int), "delay": delay, "cued": cued.astype(int),
                "noCue": (outcome == 3).astype(int), "preCue_tSession": 6.0 * np.arange(n_trials) + 5.0,
                "preCue_sinceLastLick": np.where(rng.random(n_trials) < 0.03, np.nan, since)}))
            sessions.append({"animal": animal, "session": session, "sessionIndex": s + 1, "phase": "fixed",
                             "stageIndex": s + 1})
    return pd.concat(trials, ignore_index=True), pd.DataFrame(sessions)


_cache = {}


def fitted():
    """Folder with the simulated tables and a trained model, made once per run."""
    if not _cache:
        tmp = tempfile.TemporaryDirectory()
        d = tmp.name
        trials, sessions = simulate()
        trials.to_csv(os.path.join(d, "trials.csv"), index=False, na_rep="NaN")
        sessions.to_csv(os.path.join(d, "sessions.csv"), index=False)
        train.main(["--trials", os.path.join(d, "trials.csv"), "--sessions", os.path.join(d, "sessions.csv"),
                    "--out", os.path.join(d, "model"), "--folds", "2", "--seeds", "0", "1", "--hidden", "32",
                    "--max-epochs", "30", "--batch-sessions", "4", "--session-labels", "--device", "cpu"])
        _cache.update(tmp=tmp, dir=d, trials=trials)
    return _cache["dir"], _cache["trials"]


def run_predict(d, trials, name):
    trials.to_csv(os.path.join(d, name + ".csv"), index=False, na_rep="NaN")
    predict.main(["--trials", os.path.join(d, name + ".csv"), "--sessions", os.path.join(d, "sessions.csv"),
                  "--model", os.path.join(d, "model"), "--out", os.path.join(d, name + "_pred.csv"), "--device", "cpu"])
    return pd.read_csv(os.path.join(d, name + "_pred.csv"))


def test_files_and_table():
    d, trials = fitted()
    for f in ["config.json", "folds.csv", "training.log", "predictions.csv", "scores.csv",
              "fold1_seed0.pt", "fold1_seed1.pt", "fold2_seed0.pt", "fold2_seed1.pt"]:
        assert os.path.exists(os.path.join(d, "model", f)), f
    p = pd.read_csv(os.path.join(d, "model", "predictions.csv"))
    scored = trials[(trials.cued == 1) & trials.outcome.isin([0, 1]) & (trials.lickTime > 0)]
    assert list(p.columns) == COLUMNS
    assert len(p) == len(scored) and not p.duplicated(["session", "trialNum"]).any()
    assert np.isfinite(p[COLUMNS[3:]].to_numpy()).all()
    assert (p.gru_predMedian > 0).all() and p.gru_cdf.between(0, 1).all() and set(p.gru_fold) == {1, 2}
    folds = pd.read_csv(os.path.join(d, "model", "folds.csv"))
    joined = p.merge(scored[["animal", "session", "trialNum"]], on=["session", "trialNum"]).merge(folds, on="animal")
    assert len(joined) == len(p) and (joined.gru_fold == joined.fold).all()


def test_scores():
    d, trials = fitted()
    s = pd.read_csv(os.path.join(d, "model", "scores.csv")).set_index("set")
    y = np.log(trials.lickTime[(trials.cued == 1) & (trials.lickTime > 0)])
    reference = np.mean(-0.5 * np.log(2 * np.pi * y.var()) - 0.5 * (y - y.mean()) ** 2 / y.var() - y)
    assert s.loc["all", "llPerTrial"] > reference + 0.1, (s.loc["all", "llPerTrial"], reference)
    assert s.loc["all", "rLogWithin"] > 0.1 and s.loc["all", "mae"] < 1.0


def test_predict_matches_train():
    d, trials = fitted()
    p = pd.read_csv(os.path.join(d, "model", "predictions.csv"))
    q = run_predict(d, trials, "same")
    assert (p[COLUMNS[:3]] == q[COLUMNS[:3]]).all().all()
    assert np.allclose(p[COLUMNS[3:]], q[COLUMNS[3:]], rtol=1e-4, atol=1e-5)
    new = trials.assign(animal="N" + trials.animal, session="N" + trials.session)
    sessions = pd.read_csv(os.path.join(d, "sessions.csv"))
    both = pd.concat([sessions, sessions.assign(animal="N" + sessions.animal, session="N" + sessions.session)])
    both.to_csv(os.path.join(d, "sessions.csv"), index=False)
    assert (run_predict(d, new, "new").gru_fold == 0).all()


def test_inputs_precede_the_lick():
    d, trials = fitted()
    p = pd.read_csv(os.path.join(d, "model", "predictions.csv")).set_index(["session", "trialNum"])
    session, cut = trials.session.iloc[0], 60
    row = (trials.session == session) & (trials.trialNum >= cut)
    later = (trials.session == session) & (trials.trialNum > cut)
    changed = trials.copy()
    changed["delay"] = 9.0
    changed.loc[row, "lickTime"] = 0.3
    changed.loc[row, "outcome"] = 0.0
    changed.loc[row, "rewarded"] = 0
    changed.loc[later, "preCue_sinceLastLick"] = 20.0
    q = run_predict(d, changed, "changed").set_index(["session", "trialNum"])
    same = [k for k in q.index if k[0] != session or k[1] <= cut]
    assert np.allclose(p.loc[same, "gru_predMedian"], q.loc[same, "gru_predMedian"], rtol=1e-5)
    after = [k for k in q.index if k[0] == session and k[1] > cut]
    assert not np.allclose(p.loc[after, "gru_predMedian"], q.loc[after, "gru_predMedian"], rtol=1e-3)


if __name__ == "__main__":
    t0 = time.time()
    for test in [test_files_and_table, test_scores, test_predict_matches_train, test_inputs_precede_the_lick]:
        test()
        print(f"passed {test.__name__}", flush=True)
    print(f"all tests passed in {time.time() - t0:.0f} s")
