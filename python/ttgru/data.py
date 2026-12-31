"""Trial tables and network inputs.

Trial table (CSV, one row per trial of every session, written from the MATLAB dataset with
``writetable(D.trials, 'trials.csv')``). Columns read:

    animal, session   names (text)
    trialNum          trial number within the session, unique per session
    lickTime          time from the cue to the first lick (s), NaN without a lick
    outcome           0 early lick, 1 reward, 2 no response, 3 no-cue trial, NaN for an excluded
                      trial. Other codes are accepted
    rewarded, cued    logical, stored as 1/0 or true/false
    preCue_*          optional before-cue covariates, see PRECUE_COLUMNS

Session table (CSV, one row per session, ``writetable(D.sessions, 'sessions.csv')``), read only
when session labels are used: animal, session, sessionIndex, phase, stageIndex.

No other column is read. The required delay is not an input in any form: the column ``delay`` is
not read, and no input is computed from the delay of any trial.

Scored trials are the trials with ``cued`` true, outcome 0 or 1, and a positive lick time. Every
trial of the table, scored or not, is a step of the input sequence of its session.

Inputs of trial t. The previous trial is the preceding row of the same session, and its inputs are
0 on the first trial of a session.

    prevLick            1 when the previous trial has a lick time
    prevLogLick         log lick time of the previous trial (s, clipped to [1e-4, 60]) plus 0.5,
                        0 without a lick
    prevEarly           outcome of the previous trial equal to 0
    prevReward          ``rewarded`` of the previous trial
    prevNoResponse      outcome of the previous trial equal to 2
    prevNoCue           outcome of the previous trial equal to 3
    prevOtherOutcome    outcome of the previous trial defined and outside 0 to 3
    prevExcluded        outcome of the previous trial NaN
    sessionStart        1 on the first trial of the session
    logPosition         log(1 + p) / 7, p the number of earlier trials of the session
    <covariate>         before-cue covariate v of trial t as sign(v) log(1 + |v|), clipped to
                        [-12, 12], 0 when v is missing. One input per covariate column present
    <covariate>_missing 1 when v is missing

Session labels (optional, off by default), constant within a session:

    logSessionIndex     log(sessionIndex) / 3.5
    logStageIndex       log(1 + stageIndex) / 3, 0 when stageIndex is undefined
    phase_<name>        1 for the phase of the session, one input per phase of the training data

The phase and the stage index are assigned from the delay schedule of the animal's sessions. Animal
identity, line, genotype, group, and sex are not inputs.
"""
from dataclasses import dataclass

import numpy as np
import pandas as pd

TRIAL_COLUMNS = ("animal", "session", "trialNum", "lickTime", "rewarded", "outcome", "cued")
SESSION_COLUMNS = ("animal", "session", "sessionIndex", "phase", "stageIndex")

# Before-cue covariates of a trial, known at its cue onset. Times in s on the session clock.
PRECUE_COLUMNS = (
    "preCue_tSession",        # cue onset minus the start of the first trial of the session
    "preCue_cueInterval",     # cue onset minus the previous cue onset
    "preCue_nLicks",          # licks of the trial before its cue onset
    "preCue_stopLickPeriod",  # first entry into the no-lick period to its end, restarts included
    "preCue_stopLickTimer",   # no-lick timer of the trial
    "preCue_sinceLastLick",   # cue onset minus the last lick before it
    "preCue_itiLicks",        # licks from the first lick after the previous cue onset to the cue onset
    "preCue_itiDuration",     # duration of that interval
    "preCue_itiLickRate",     # preCue_itiLicks / preCue_itiDuration (1/s)
)

MIN_LICK, MAX_LICK = 1e-4, 16.0  # s, lick times are clipped to this range in the likelihood
MAX_PREV_LICK = 60.0             # s, upper clip of the previous lick time as an input


def _logical(col):
    """Boolean array from a logical column stored as 1/0, True/False, or text."""
    if col.dtype == object:
        return col.astype(str).str.strip().str.lower().isin(["1", "true"]).to_numpy()
    return col.fillna(0).to_numpy(float) != 0


def read_tables(trials_csv, sessions_csv=None):
    """Trial table sorted by animal, session, and trialNum, with the session columns when given.

    Only the columns of TRIAL_COLUMNS, PRECUE_COLUMNS, and SESSION_COLUMNS are read.
    """
    names = {"animal": str, "session": str}
    want = set(TRIAL_COLUMNS) | set(PRECUE_COLUMNS)
    t = pd.read_csv(trials_csv, usecols=lambda c: c in want, dtype=names, low_memory=False)
    missing = [c for c in TRIAL_COLUMNS if c not in t.columns]
    if missing:
        raise ValueError(f"trial table lacks the columns {missing}")
    t["cued"], t["rewarded"] = _logical(t["cued"]), _logical(t["rewarded"])
    if t.duplicated(["session", "trialNum"]).any():
        raise ValueError("trialNum is not unique within a session")
    if t.groupby("session")["animal"].nunique().max() > 1:
        raise ValueError("a session name occurs under two animals")
    if sessions_csv is not None:
        s = pd.read_csv(sessions_csv, usecols=lambda c: c in SESSION_COLUMNS, dtype=names)
        missing = [c for c in SESSION_COLUMNS if c not in s.columns]
        if missing:
            raise ValueError(f"session table lacks the columns {missing}")
        absent = sorted(set(t["session"]) - set(s["session"]))
        if absent:
            raise ValueError(f"{len(absent)} sessions of the trial table are absent from the session table")
        t = t.merge(s.drop(columns="animal"), on="session", how="left", validate="many_to_one")
    return t.sort_values(["animal", "session", "trialNum"], kind="stable").reset_index(drop=True)


def input_spec(trials, precue=True, session_labels=False):
    """Input specification of a training table: the covariate columns present and the phases."""
    spec = {"precue": [c for c in PRECUE_COLUMNS if c in trials.columns] if precue else [],
            "session_labels": bool(session_labels), "phases": []}
    if session_labels:
        if "phase" not in trials.columns:
            raise ValueError("session labels need the session table")
        spec["phases"] = sorted(trials["phase"].astype(str).unique())
    return spec


@dataclass
class Dataset:
    """Inputs and targets of a trial table, one row per trial, the rows of a session contiguous."""

    x: np.ndarray          # [n, F] inputs
    log_t: np.ndarray      # [n] log lick time (s) of scored trials, 0 elsewhere
    scored: np.ndarray     # [n] scored trials
    animal: np.ndarray     # [n]
    session: np.ndarray    # [n]
    trial_num: np.ndarray  # [n]
    lick_time: np.ndarray  # [n] s
    names: list            # F input names
    bounds: list           # (first row, last row + 1) of every session
    spec: dict             # input specification (input_spec)

    def sessions_of(self, animals):
        """Indices into ``bounds`` of the sessions of the given animals."""
        keep = set(animals)
        return [k for k, (a, _) in enumerate(self.bounds) if self.animal[a] in keep]


def build(trials, spec):
    """Dataset of a table from read_tables under an input specification from input_spec."""
    n = len(trials)
    session = trials["session"].to_numpy()
    start = np.r_[True, session[1:] != session[:-1]]
    first = np.flatnonzero(start)
    pos = np.arange(n) - np.repeat(first, np.diff(np.r_[first, n]))
    lt = trials["lickTime"].to_numpy(float)
    oc = trials["outcome"].to_numpy(float)
    has = np.isfinite(lt) & (lt > 0)
    scored = trials["cued"].to_numpy(bool) & np.isin(oc, [0, 1]) & has

    def prev(a):
        b = np.zeros(n)
        b[1:] = a[:-1]
        b[start] = 0.0
        return b

    with np.errstate(divide="ignore", invalid="ignore"):
        log_prev = np.where(has, np.log(np.clip(lt, MIN_LICK, MAX_PREV_LICK)) + 0.5, 0.0)
        log_t = np.where(scored, np.log(np.clip(lt, MIN_LICK, MAX_LICK)), 0.0)
    f = {
        "prevLick": prev(has),
        "prevLogLick": prev(log_prev),
        "prevEarly": prev(oc == 0),
        "prevReward": prev(trials["rewarded"].to_numpy(bool)),
        "prevNoResponse": prev(oc == 2),
        "prevNoCue": prev(oc == 3),
        "prevOtherOutcome": prev(np.isfinite(oc) & ~np.isin(oc, [0, 1, 2, 3])),
        "prevExcluded": prev(~np.isfinite(oc)),
        "sessionStart": start,
        "logPosition": np.log1p(pos) / 7.0,
    }
    for c in spec["precue"]:
        if c not in trials.columns:
            raise ValueError(f"the model uses the covariate {c}, which the trial table lacks")
        v = trials[c].to_numpy(float)
        ok = np.isfinite(v)
        v = np.where(ok, v, 0.0)
        f[c] = np.clip(np.sign(v) * np.log1p(np.abs(v)), -12, 12)
        f[c + "_missing"] = ~ok
    if spec["session_labels"]:
        if "phase" not in trials.columns:
            raise ValueError("the model uses session labels, which need the session table")
        si = trials["stageIndex"].to_numpy(float)
        f["logSessionIndex"] = np.log(trials["sessionIndex"].to_numpy(float)) / 3.5
        f["logStageIndex"] = np.where(np.isfinite(si) & (si >= 0), np.log1p(np.clip(si, 0, None)), 0.0) / 3.0
        phase = trials["phase"].astype(str).to_numpy()
        for p in spec["phases"]:
            f["phase_" + p] = phase == p
    names = list(f)
    return Dataset(
        x=np.stack([np.asarray(f[k], float) for k in names], 1).astype(np.float32),
        log_t=log_t.astype(np.float32), scored=scored,
        animal=trials["animal"].to_numpy(), session=session,
        trial_num=trials["trialNum"].to_numpy(), lick_time=lt, names=names,
        bounds=list(zip(first.tolist(), np.r_[first[1:], n].tolist())), spec=spec,
    )
