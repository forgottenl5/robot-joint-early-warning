"""
Early-warning benchmark for robot joint degradation.

Scores a detector the way an operator experiences it, not only by healthy-vs-faulty separation:

  alarm_time   When the detector first raises an alarm that holds for `persist` consecutive
               readings, relative to the reference event (negative = before it). For ME-AD the
               reference is the end of the run; for Sheffield it is the labelled onset of the oil leak.
  false_alarms Share of readings above threshold over a long stretch of healthy operation that is
               disjoint from the calibration stretch.
  auroc        Healthy-versus-faulty separation on the dataset's own test windows, for comparison
               with earlier work.

Threshold rule (fixed for every detector): the `q` quantile of the detector's scores over the
calibration stretch. A detector sees only data up to the reading it scores; it may learn from
the calibration stretch, never from anything after it.

Each dataset is given as a list of units; a unit is a dict with
  t        : array of reading times (cycle index or hours), increasing
  X        : feature matrix (n_readings, n_features), with names in `features`
  calib    : boolean mask of the calibration stretch (healthy, used to learn and set the threshold)
  healthy  : boolean mask of the healthy evaluation stretch (false-alarm rate)
  faulty   : boolean mask of the faulty test window (AUROC)
  t_ref    : time of the reference event
"""
import numpy as np
import pandas as pd


# ---------------------------------------------------------------- scoring
def auroc(h, f):
    h, f = np.asarray(h, float), np.asarray(f, float)
    h, f = h[np.isfinite(h)], f[np.isfinite(f)]
    if len(h) == 0 or len(f) == 0:
        return np.nan
    r = pd.Series(np.r_[h, f]).rank().values
    return (r[len(h):].sum() - len(f) * (len(f) + 1) / 2) / (len(h) * len(f))


def score_unit(unit, s, q=0.99, persist=3):
    s = np.asarray(s, float)
    cal = s[unit["calib"] & np.isfinite(s)]
    thr = np.quantile(cal, q) if len(cal) else np.nan
    last_cal = np.where(unit["calib"])[0].max()
    above = (s > thr) & (np.arange(len(s)) > last_cal) & np.isfinite(s)
    run = np.convolve(above.astype(int), np.ones(persist, int), "full")[:len(above)] >= persist
    alarm_time = unit["t"][np.argmax(run) - (persist - 1)] - unit["t_ref"] if run.any() else np.nan
    hm = unit["healthy"] & np.isfinite(s)
    return dict(alarm_time=alarm_time,
                false_alarms=float(np.mean(s[hm] > thr)) if hm.any() else np.nan,
                auroc=auroc(s[unit["healthy"]], s[unit["faulty"]]))


def evaluate(units, detector, **kw):
    rows = [dict(unit=u.get("name", i), **score_unit(u, detector(u), **kw)) for i, u in enumerate(units)]
    return pd.DataFrame(rows)


def summarize(df):
    return dict(alarm_time_median=df.alarm_time.median(), alarm_time_min=df.alarm_time.min(), alarm_time_max=df.alarm_time.max(),
                false_alarms_median=df.false_alarms.median(), auroc_median=df.auroc.median(), auroc_min=df.auroc.min(),
                units_no_alarm=int(df.alarm_time.isna().sum()))


# ---------------------------------------------------------------- baseline detectors (no simulation)
def single_feature(name, sign=+1):
    """Raw value of one feature (sign=-1 for features expected to fall)."""
    def det(u):
        return sign * u["X"][:, u["features"].index(name)]
    det.__name__ = f"{name} ({'rise' if sign > 0 else 'fall'})"
    return det


def two_sided(name):
    """Distance of one feature from its calibration median, in calibration standard deviations."""
    def det(u):
        x = u["X"][:, u["features"].index(name)]; c = x[u["calib"]]
        return np.abs(x - np.nanmedian(c)) / (np.nanstd(c) + 1e-12)
    det.__name__ = f"{name} (either direction)"
    return det


def healthy_distance(names=None):
    """Distance from the calibration stretch across all (or chosen) features, z-scored per feature."""
    def det(u):
        idx = [u["features"].index(n) for n in names] if names else list(range(u["X"].shape[1]))
        X = u["X"][:, idx]; C = X[u["calib"]]
        z = (X - np.nanmedian(C, 0)) / (np.nanstd(C, 0) + 1e-12)
        return np.sqrt(np.nansum(z ** 2, 1))
    det.__name__ = "healthy distance" + (f" ({', '.join(names)})" if names else " (all features)")
    return det


def drift_robust(names=None, window=200, lag=20):
    """Distance from a rolling median of the readings `lag` to `lag + window` back, so slow drift is
    absorbed and only changes faster than the window raise the score. Scale from the calibration stretch."""
    def det(u):
        idx = [u["features"].index(n) for n in names] if names else list(range(u["X"].shape[1]))
        X = pd.DataFrame(u["X"][:, idx])
        ref = X.shift(lag).rolling(window, min_periods=max(5, window // 4)).median()
        sd = np.nanstd(u["X"][:, idx][u["calib"]], 0) + 1e-12
        z = (X - ref).values / sd
        return np.sqrt(np.nansum(z ** 2, 1)) * np.where(ref.notna().all(1).values, 1.0, np.nan)
    det.__name__ = f"drift-robust distance, window {window}" + (f" ({', '.join(names)})" if names else "")
    return det
