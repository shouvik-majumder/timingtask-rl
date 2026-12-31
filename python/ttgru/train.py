"""Training with animal folds.

    python -m ttgru.train --trials trials.csv --sessions sessions.csv --out outDir

Animals are dealt at random to ``--folds`` folds (default 5), or assigned by ``--fold-file`` (CSV
with columns animal and fold, folds numbered from 1). For every fold and every seed (default 0 to
4) one network is trained on the animals of the other folds. A fraction of these animals (default
0.15, at least one animal, drawn per fold and seed) is held out for validation.

Procedure for one network. A batch holds 32 whole sessions padded to a common length. The loss is
the mean negative log density of the lick time over the scored trials of the batch, and its
gradient passes through all trials of every session. The optimiser is AdamW (learning rate 2e-3,
weight decay 1e-2), and the gradient norm is clipped at 1. After every epoch the mean log density
of the validation animals is computed. The learning rate is halved on the third consecutive epoch
without improvement (ReduceLROnPlateau, patience 2), and training stops after 6 consecutive epochs
without an improvement above 1e-4 or after ``--max-epochs`` epochs. The network of the last epoch
that improved the validation log density by more than 1e-4 is kept.

Files written to ``outDir``:

    config.json           input names, input specification, network sizes, training settings
    folds.csv             animal, fold
    fold<k>_seed<s>.pt    network parameters (state dictionary)
    training.log          one line per epoch: training and validation log density, learning rate
    predictions.csv       prediction table of ttgru.predict, every trial predicted by the networks
                          of its animal's fold
    scores.csv            scores of predictions.csv over all trials and per fold (ttgru.score)

The before-cue covariates of ttgru.data.PRECUE_COLUMNS present in the trial table are inputs unless
``--no-precue`` is given. ``--session-labels`` adds the session index, the stage index, and the
phase of the session as inputs and requires ``--sessions``.
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
import torch
from torch.nn.utils.rnn import pad_sequence

from . import __version__
from . import data as ttdata
from .model import LickTimeGRU, Mixture
from .predict import predict
from .score import score_table

SETTINGS = {
    "hidden": 128,           # units of the input layer, the GRU, and the output layer
    "n_lognormal": 6,        # log-normal components of the mixture
    "dropout": 0.1,
    "lr": 2e-3,
    "weight_decay": 1e-2,
    "batch_sessions": 32,
    "max_epochs": 100,
    "patience": 6,           # consecutive epochs without improvement before training stops
    "lr_patience": 2,        # patience of ReduceLROnPlateau, which halves the learning rate
    "val_fraction": 0.15,    # fraction of the training animals held out for validation
}


def assign_folds(animals, n_folds, seed=0):
    """Random assignment of animals to folds 1..n_folds of near-equal size."""
    animals = sorted(set(animals))
    if len(animals) < n_folds:
        raise ValueError(f"{len(animals)} animals cannot fill {n_folds} folds")
    order = np.random.default_rng(seed).permutation(len(animals))
    return {animals[i]: 1 + j % n_folds for j, i in enumerate(order)}


def session_tensors(data, device):
    """Inputs, log lick times, and scored masks of every session as tensors on the device."""
    x, y, m = (torch.as_tensor(v, device=device) for v in (data.x, data.log_t, data.scored))
    return [(x[a:b], y[a:b], m[a:b]) for a, b in data.bounds]


def _batch(sessions, index):
    return tuple(pad_sequence([sessions[i][j] for i in index], batch_first=True) for j in range(3))


def mean_log_density(net, sessions, index, batch_sessions=64):
    """Mean log density over the scored trials of the given sessions, without dropout."""
    net.eval()
    total, n = 0.0, 0
    index = sorted(index, key=lambda i: len(sessions[i][0]))
    with torch.no_grad():
        for i in range(0, len(index), batch_sessions):
            x, y, m = _batch(sessions, index[i:i + batch_sessions])
            ll = Mixture.from_output(net(x), net.n_lognormal).log_density(y)[m]
            total, n = total + ll.sum().item(), n + ll.numel()
    return total / max(n, 1)


def fit(sessions, train_index, val_index, n_inputs, settings, seed=0, device="cpu", log=lambda s: None):
    """One network trained on the sessions train_index with early stopping on val_index.

    Returns the network of the best epoch and its validation log density per trial.
    """
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    net = LickTimeGRU(n_inputs, settings["hidden"], settings["n_lognormal"], settings["dropout"]).to(device)
    opt = torch.optim.AdamW(net.parameters(), lr=settings["lr"], weight_decay=settings["weight_decay"])
    sched = torch.optim.lr_scheduler.ReduceLROnPlateau(opt, factor=0.5, patience=settings["lr_patience"])
    best, best_state, stale = -np.inf, None, 0
    for epoch in range(settings["max_epochs"]):
        net.train()
        order = rng.permutation(train_index)
        total, n = 0.0, 0
        for i in range(0, len(order), settings["batch_sessions"]):
            x, y, m = _batch(sessions, order[i:i + settings["batch_sessions"]])
            if not m.any():
                continue
            loss = -Mixture.from_output(net(x), net.n_lognormal).log_density(y)[m].mean()
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 1.0)
            opt.step()
            total, n = total - loss.item() * int(m.sum()), n + int(m.sum())
        val = mean_log_density(net, sessions, val_index)
        log(f"epoch {epoch:3d} train {total / max(n, 1):.4f} validation {val:.4f} lr {opt.param_groups[0]['lr']:.1e}")
        sched.step(-val)
        if best_state is None or val > best + 1e-4:
            best, stale = val, 0
            best_state = {k: v.detach().clone() for k, v in net.state_dict().items()}
        else:
            stale += 1
            if stale >= settings["patience"]:
                break
    net.load_state_dict(best_state)
    return net.eval(), best


def train(data, folds, out_dir, seeds=(0, 1, 2, 3, 4), device="cpu", **settings):
    """Trains one network per fold and seed and writes config.json, folds.csv, and the networks.

    data is a Dataset, folds maps every animal to its fold, and settings replace entries of
    SETTINGS. Returns the networks as a dictionary fold -> list.
    """
    settings = {**SETTINGS, **settings}
    os.makedirs(out_dir, exist_ok=True)
    config = {"version": __version__, "inputs": data.names, "spec": data.spec, "seeds": list(seeds), **settings}
    with open(os.path.join(out_dir, "config.json"), "w") as f:
        json.dump(config, f, indent=2)
    pd.DataFrame(sorted(folds.items()), columns=["animal", "fold"]).to_csv(os.path.join(out_dir, "folds.csv"), index=False)
    sessions = session_tensors(data, device)
    nets = {}
    with open(os.path.join(out_dir, "training.log"), "w") as logfile:
        def log(s):
            logfile.write(s + "\n")
            logfile.flush()

        for k in sorted(set(folds.values())):
            rest = sorted(a for a, f in folds.items() if f != k)
            n_val = max(1, round(settings["val_fraction"] * len(rest)))
            if len(rest) - n_val < 1:
                raise ValueError(f"fold {k} leaves {len(rest)} animals for training and validation, at least 2 are needed")
            for seed in seeds:
                val = set(np.random.default_rng([seed, k]).choice(rest, n_val, replace=False).tolist())
                log(f"fold {k} seed {seed}: {len(rest) - n_val} training animals, validation animals {sorted(val)}")
                net, best = fit(sessions, data.sessions_of(set(rest) - val), data.sessions_of(val), data.x.shape[1],
                                settings, seed=1000 * seed + k, device=device, log=log)
                torch.save(net.state_dict(), os.path.join(out_dir, f"fold{k}_seed{seed}.pt"))
                nets.setdefault(k, []).append(net)
                print(f"fold {k} seed {seed}: validation log density {best:.4f} per trial", flush=True)
    return nets


def main(argv=None):
    ap = argparse.ArgumentParser(description="Train the lick-time GRU with animal folds.")
    ap.add_argument("--trials", required=True, help="trial table (CSV)")
    ap.add_argument("--sessions", default=None, help="session table (CSV), required with --session-labels")
    ap.add_argument("--out", required=True, help="output folder")
    ap.add_argument("--folds", type=int, default=5, help="number of animal folds")
    ap.add_argument("--fold-file", default=None, help="CSV with columns animal and fold, replaces the random folds")
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2, 3, 4], help="one network per fold and seed")
    ap.add_argument("--session-labels", action="store_true", help="session index, stage index and phase as inputs")
    ap.add_argument("--no-precue", action="store_true", help="no before-cue covariates as inputs")
    ap.add_argument("--hidden", type=int, default=SETTINGS["hidden"])
    ap.add_argument("--max-epochs", type=int, default=SETTINGS["max_epochs"])
    ap.add_argument("--batch-sessions", type=int, default=SETTINGS["batch_sessions"], help="sessions per gradient step")
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    a = ap.parse_args(argv)

    trials = ttdata.read_tables(a.trials, a.sessions)
    spec = ttdata.input_spec(trials, precue=not a.no_precue, session_labels=a.session_labels)
    data = ttdata.build(trials, spec)
    animals = sorted(set(data.animal))
    if a.fold_file:
        table = pd.read_csv(a.fold_file, dtype={"animal": str})
        folds = dict(zip(table["animal"], table["fold"].astype(int)))
        absent = [x for x in animals if x not in folds]
        if absent:
            raise ValueError(f"animals without a fold: {absent}")
        folds = {x: folds[x] for x in animals}
    else:
        folds = assign_folds(animals, a.folds)
    print(f"{len(animals)} animals, {len(data.bounds)} sessions, {int(data.scored.sum())} scored trials, "
          f"{len(data.names)} inputs, device {a.device}", flush=True)
    nets = train(data, folds, a.out, seeds=a.seeds, device=a.device, hidden=a.hidden, max_epochs=a.max_epochs,
                 batch_sessions=a.batch_sessions)
    pred = predict(data, nets, folds, a.device)
    pred.to_csv(os.path.join(a.out, "predictions.csv"), index=False)
    scores = score_table(pred, data.lick_time[data.scored])
    scores.to_csv(os.path.join(a.out, "scores.csv"), index=False)
    print(scores.to_string(index=False))


if __name__ == "__main__":
    main()
