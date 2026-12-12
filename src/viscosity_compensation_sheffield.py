"""
Negative result, kept on purpose: physics-based temperature compensation on the Sheffield test.

Question: cold restarts set off every Sheffield detector first, because a cold joint draws more current.
Does subtracting the current that oil viscosity predicts at each temperature remove those false alarms?

Model (fixed before any result was seen)
  - KUKA specifies Castrol Optigear Synthetic RO 150 for its gear units. Castrol's datasheet gives
    150 mm2/s at 40 C and 18.0 mm2/s at 100 C; the ASTM D341 (Walther) equation interpolates between them.
    Dynamic viscosity uses a density of 868 kg/m3 at 15 C with thermal expansion 0.00064 /K.
  - Joint-3 motor current at each fingerprint speed = a + b * mu(T)^n, n = 1 (viscous shear in an oil film),
    n = 0.5 as a robustness check; a and b fitted on the calibration stretch (first 40 days).
  - Detectors score the residual (measured - predicted), with the scoring rules of run_benchmark_sheffield.py.

Result: no improvement. The model predicts cold-start current to within ~12%, but healthy current varies by
only 1-2%, so the residual still flags every cold restart. The calibration stretch covers 62-67 C with a
single cold reading, so healthy cold behaviour cannot be learned from this dataset.

Usage:  python viscosity_compensation_sheffield.py [cache_folder]   (the folder run_benchmark_sheffield.py fills)
"""
import os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import benchmark as B

CACHE = sys.argv[1] if len(sys.argv) > 1 else "sheffield_cache"
COOL1, LEAK, DRAIN = pd.Timestamp("2023-01-09 16:13"), pd.Timestamp("2023-01-19 19:13"), pd.Timestamp("2023-04-20 16:32")
SPEEDS = ("10", "50", "100")

_ll = lambda v: np.log10(np.log10(v + 0.7))
_B = (_ll(150.0) - _ll(18.0)) / (np.log10(373.15) - np.log10(313.15)); _A = _ll(150.0) + _B * np.log10(313.15)


def viscosity_mPas(t_c):
    t_c = np.asarray(t_c, float); nu = 10 ** (10 ** (_A - _B * np.log10(t_c + 273.15))) - 0.7
    return nu * 868 * (1 - 0.00064 * (t_c - 15)) / 1000


def main():
    d = pd.read_csv(os.path.join(CACHE, "sheffield_features.csv"), parse_dates=["t"])
    d = d[d.err.isna() | (d.err == "")].sort_values("t").reset_index(drop=True)
    d = d[(d.cur3_3_100 >= 0.5) & (d.cur3_3_10 >= 0.2)].reset_index(drop=True)
    t0 = d.t.iloc[0]; d["h"] = (d.t - t0).dt.total_seconds() / 3600
    t_leak = (LEAK - t0).total_seconds() / 3600; t_drain = (DRAIN - t0).total_seconds() / 3600
    calib = (d.h < 40 * 24).values; healthy = ((d.h >= 40 * 24) & (d.t < COOL1)).values; faulty = (d.t >= LEAK).values
    rows = []

    def score(model, X, names):
        u = dict(t=d.h.values, X=X, features=names, calib=calib, healthy=healthy, faulty=faulty, t_ref=t_leak)
        for det in [B.two_sided(f) for f in names] + [B.healthy_distance()]:
            r = B.score_unit(u, det(u))
            at = t0 + pd.Timedelta(hours=r["alarm_time"] + t_leak) if np.isfinite(r["alarm_time"]) else pd.NaT
            rows.append(dict(model=model, detector=det.__name__, alarm=at.strftime("%Y-%m-%d %H:%M") if pd.notna(at) else "none",
                             days_vs_leak_label=r["alarm_time"] / 24, days_vs_drain=(r["alarm_time"] + t_leak - t_drain) / 24,
                             uncertain_window=bool(pd.notna(at) and COOL1 <= at < LEAK),
                             false_alarms=r["false_alarms"], auroc=r["auroc"]))

    raw = [f"cur3_3_{s}" for s in SPEEDS]
    score("raw current", d[raw].values.astype(float), raw)
    for n_exp in (1.0, 0.5):
        Mu = viscosity_mPas(d.j3.values) ** n_exp; res = []
        for s in SPEEDS:
            y = d[f"cur3_3_{s}"].values; a, b = np.linalg.lstsq(np.c_[np.ones(calib.sum()), Mu[calib]], y[calib], rcond=None)[0]
            res.append(y - (a + b * Mu))
        score(f"viscosity-compensated n={n_exp}", np.column_stack(res), [f"residual_{s}" for s in SPEEDS])
    T = pd.DataFrame(rows); T.to_csv("viscosity_compensation_sheffield.csv", index=False)
    print(T.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
