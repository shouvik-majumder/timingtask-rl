"""Ensemble prediction of lick times.

    python -m ttgru.predict --trials trials.csv --model modelDir --out predictions.csv

``modelDir`` is the output folder of ttgru.train. ``--sessions sessions.csv`` is required when the
model uses session labels. The predictive distribution of a trial is the equal-weight mixture of
the distributions of the networks used for its animal: for an animal of ``folds.csv``, the networks
of its fold, which were trained without it, and for any other animal, all networks.

Prediction table, one row per scored trial:

    session, trialNum   key of the trial
    gru_fold            fold of the animal, 0 for an animal outside folds.csv
    gru_predMedian      median of the predictive distribution, s
    gru_logLik          log predictive density of the lick time, log(1/s)
    gru_cdf             predictive probability of a lick time at or below the observed one

gru_predMedian uses the earlier trials of the session and the before-cue covariates of the trial.
gru_logLik and gru_cdf also use the lick time of the trial, clipped to [1e-4, 16] s.
"""
import argparse
import glob
import json
import os
import re

import numpy as np
import pandas as pd
import torch

from . import data as ttdata
from .model import LickTimeGRU, Mixture
from .score import score_table


def load_model(model_dir, device="cpu"):
    """Networks by fold, configuration, and animal folds of a folder written by ttgru.train."""
    with open(os.path.join(model_dir, "config.json")) as f:
        config = json.load(f)
    table = pd.read_csv(os.path.join(model_dir, "folds.csv"), dtype={"animal": str})
    folds = dict(zip(table["animal"], table["fold"].astype(int)))
    nets = {}
    for path in sorted(glob.glob(os.path.join(model_dir, "fold*_seed*.pt"))):
        k = int(re.search(r"fold(\d+)_seed", os.path.basename(path)).group(1))
        net = LickTimeGRU(len(config["inputs"]), config["hidden"], config["n_lognormal"], config["dropout"])
        net.load_state_dict(torch.load(path, map_location="cpu"))
        nets.setdefault(k, []).append(net.to(device).eval())
    if not nets:
        raise FileNotFoundError(f"no network files in {model_dir}")
    return nets, config, folds


def predict(data, nets, folds, device="cpu"):
    """Prediction table of the scored trials of a Dataset.

    nets maps a fold to its networks and folds an animal to its fold. Every session is run from a
    zero recurrent state.
    """
    every = [net for k in sorted(nets) for net in nets[k]]
    x = torch.as_tensor(data.x, device=device)
    log_t = torch.as_tensor(data.log_t, device=device)
    n = len(data.scored)
    fold = np.zeros(n, int)
    med, ll, cdf = (np.full(n, np.nan) for _ in range(3))
    with torch.no_grad():
        for a, b in data.bounds:
            k = folds.get(data.animal[a], 0)
            if k and k not in nets:
                raise KeyError(f"no network of fold {k}")
            members = nets[k] if k else every
            mix = Mixture.average([Mixture.from_output(net(x[None, a:b])[0], net.n_lognormal) for net in members])
            fold[a:b] = k
            med[a:b] = mix.median().cpu().numpy()
            ll[a:b] = mix.log_density(log_t[a:b]).cpu().numpy()
            cdf[a:b] = mix.cdf(log_t[a:b]).cpu().numpy()
    s = data.scored
    return pd.DataFrame({"session": data.session[s], "trialNum": data.trial_num[s], "gru_fold": fold[s],
                         "gru_predMedian": med[s], "gru_logLik": ll[s], "gru_cdf": cdf[s]})


def main(argv=None):
    ap = argparse.ArgumentParser(description="Lick-time predictions of a trained ensemble.")
    ap.add_argument("--trials", required=True, help="trial table (CSV)")
    ap.add_argument("--sessions", default=None, help="session table (CSV), required with session labels")
    ap.add_argument("--model", required=True, help="output folder of ttgru.train")
    ap.add_argument("--out", required=True, help="prediction table (CSV)")
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    a = ap.parse_args(argv)
    nets, config, folds = load_model(a.model, a.device)
    data = ttdata.build(ttdata.read_tables(a.trials, a.sessions), config["spec"])
    pred = predict(data, nets, folds, a.device)
    pred.to_csv(a.out, index=False)
    print(score_table(pred, data.lick_time[data.scored]).to_string(index=False))


if __name__ == "__main__":
    main()
