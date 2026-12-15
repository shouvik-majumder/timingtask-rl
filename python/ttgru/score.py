"""Scores of a prediction table.

    nTrials      scored trials
    llPerTrial   mean log predictive density of the lick time, log(1/s)
    rLogWithin   Pearson correlation of the log predicted median with the log lick time after
                 subtracting, from each, its mean over the scored trials of the session
    mae          median absolute difference of the predicted median and the lick time, s
"""
import numpy as np
import pandas as pd


def score(session, lick_time, pred_median, log_lik):
    """Scores of one set of trials. Arguments are arrays with one entry per scored trial."""
    d = pd.DataFrame({"session": np.asarray(session), "y": np.log(np.asarray(lick_time, float)),
                      "m": np.log(np.asarray(pred_median, float))})
    y = d["y"] - d.groupby("session")["y"].transform("mean")
    m = d["m"] - d.groupby("session")["m"].transform("mean")
    r = np.corrcoef(m, y)[0, 1] if len(d) > 1 and m.std() > 1e-9 and y.std() > 1e-9 else np.nan
    return {"nTrials": len(d), "llPerTrial": float(np.mean(log_lik)), "rLogWithin": float(r),
            "mae": float(np.median(np.abs(np.asarray(lick_time, float) - np.asarray(pred_median, float))))}


def score_table(pred, lick_time):
    """Scores of a prediction table (ttgru.predict.predict) over all trials and per fold.

    lick_time holds the lick time (s) of every row of pred. Returns one row per set of trials:
    "all" and "fold<k>" for every fold of the table.
    """
    lick_time = np.asarray(lick_time, float)
    sets = [("all", np.ones(len(pred), bool))]
    sets += [(f"fold{k}", (pred["gru_fold"] == k).to_numpy()) for k in sorted(pred["gru_fold"].unique())]
    rows = [{"set": name, **score(pred["session"][m], lick_time[m], pred["gru_predMedian"][m], pred["gru_logLik"][m])}
            for name, m in sets]
    return pd.DataFrame(rows)
