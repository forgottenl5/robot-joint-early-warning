"""
Graded fault injection on ME-AD: which detector catches small, slowly growing friction faults first?

ME-AD's real fault is large (Coulomb friction ~+40%), so every detector catches it and they cannot be
told apart. Here known faults of chosen size are added to real healthy cycles, so detection delay and
the smallest detectable fault can be measured.

Design (fixed before any result was seen)
  - Fault shape: the real ME-AD fault of each path, measured as the median joint-3 torque of its last 50
    cycles minus the median of cycles 20-499, per sample along the path. Scaled so its Coulomb part
    equals 1 x the path's baseline Coulomb term; injected at 1, 2, 5, 10 or 20% of that.
  - Growth: zero before onset, linear over 100 cycles to the final size, then constant.
  - Onsets: cycles 800, 1000 and 1200 of each of the 8 Family 1 paths (24 tests per size), each followed
    for 500 cycles. All of this lies more than 200 cycles before the run's end, in healthy operation.
  - Calibration: cycles 20-499. False alarms: cycles 500-799, which never contain an injected fault.
  - Threshold rule as in benchmark.py: 99th percentile of calibration scores, alarm after 3 in a row.
  - Cycle time cannot be tested this way: injected torque does not change a cycle's duration.

Detectors
  - coulomb (rise), healthy distance, drift-robust distance: the simple detectors of benchmark.py.
  - physics matched filter: losing lubricant scales friction up at all speeds, so the expected fault is
    the path's own healthy friction, fc*sign(dq) + fv*dq, fitted on its first 20 cycles. The score is the
    calibration-whitened projection of the friction features onto that direction (the optimal linear
    detector for a known fault direction in Gaussian noise).
  - oracle matched filter: the same, using the true injected shape. Not a usable detector; an upper bound.

The physics detector is then also scored on ME-AD's real failures, without injection.

Usage:  python inject_mead.py [cache_folder]     (cache_folder holds the <op>.npz files that
                                                  run_benchmark_mead.py / sim2real_mead.py download)
"""
import os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import benchmark as B
from sim2real_mead import design, feats, first_cycles, fit_base_friction

CACHE = sys.argv[1] if len(sys.argv) > 1 else "mead_cache"
OPS = ["1050", "1051", "1052", "1053", "1100", "1101", "1102", "1103"]
DELTAS, ONSETS, RAMP, HORIZON = [0.01, 0.02, 0.05, 0.10, 0.20], [800, 1000, 1200], 100, 500
FE = ["coulomb", "viscous", "bin0", "bin1", "bin2", "bin3"]


def load(op):
    z = np.load(os.path.join(CACHE, f"{op}.npz")); nr, d = z["nrows"], z["data"]
    cuts = np.r_[0, np.cumsum(nr)]; L = int(np.bincount(nr).argmax()); idx = np.where(np.abs(nr - L) <= 20)[0]
    rs = lambda a: np.column_stack([np.interp(np.linspace(0, 1, L), np.linspace(0, 1, len(a)), a[:, k]) for k in (1, 3)])
    return z, idx, len(nr), np.stack([rs(d[cuts[i]:cuts[i + 1]].astype(float)) for i in idx])


def matched(direction, name):
    def det(u):
        C = u["X"][u["calib"]]; S = np.cov(C.T); S = S + 1e-6 * np.eye(len(S)) * np.trace(S) / len(S)
        w = np.linalg.solve(S, direction)
        return (u["X"] - np.nanmean(C, 0)) @ w / np.sqrt(direction @ w)
    det.__name__ = name
    return det


def main():
    raw = {op: load(op) for op in OPS}
    fits = {V: fit_base_friction([first_cycles(raw[f"105{V}"][0]), first_cycles(raw[f"110{V}"][0])]) for V in "0123"}
    rows = []
    for op in OPS:
        _, idx, n, cyc = raw[op]; tau = cyc[:, :, 1]; tr = idx < 20
        base = np.median(tau[tr], 0); dq = np.median(cyc[tr, :, 0], 0); m, X = design(dq)
        base_fc = np.linalg.lstsq(X, base[m], rcond=None)[0][0]
        g = np.median(tau[idx >= n - 50], 0) - np.median(tau[(idx >= 20) & (idx < 500)], 0)
        g = g / (feats(base[None] + g[None], base, dq, base_fc)[0, 0] / 100)
        F = fits[op[-1]]; tmpl = F["fc"] * np.sign(dq) + F["fv"] * dq
        f_true = feats(base[None] + g[None], base, dq, base_fc)[0]       # features are linear in torque change
        f_phys = feats(base[None] + tmpl[None], base, dq, base_fc)[0]
        Fh = feats(tau, base, dq, base_fc)
        dets = [B.single_feature("coulomb", +1), B.healthy_distance(), B.drift_robust(window=200),
                matched(f_phys, "physics matched filter"), matched(f_true, "oracle matched filter (true shape)")]
        for on in ONSETS:
            for dl in DELTAS:
                Xi = Fh + (dl * np.clip((idx - on) / RAMP, 0, 1))[:, None] * f_true[None]
                Xi[idx > on + HORIZON] = np.nan
                u = dict(t=idx.astype(float), X=Xi, features=FE, calib=(idx >= 20) & (idx < 500),
                         healthy=(idx >= 500) & (idx < 800), faulty=(idx >= on + RAMP) & (idx <= on + HORIZON), t_ref=float(on))
                for det in dets:
                    r = B.score_unit(u, det(u)); at = r["alarm_time"]
                    rows.append(dict(op=op, onset=on, delta=dl, detector=det.__name__,
                                     delay=at if np.isfinite(at) and at >= 0 else np.nan,
                                     early=bool(np.isfinite(at) and at < 0), fa=r["false_alarms"], auroc=r["auroc"]))
        print(op, "template/true cosine %.2f" % (f_phys @ f_true / np.linalg.norm(f_phys) / np.linalg.norm(f_true)), flush=True)
    R = pd.DataFrame(rows)
    S = R.groupby(["detector", "delta"]).agg(detected=("delay", lambda x: int(x.notna().sum())), tests=("delay", "size"),
                                              alarm_before_onset=("early", "sum"), delay_median=("delay", "median"),
                                              false_alarms_median=("fa", "median"), auroc_median=("auroc", "median")).reset_index()
    R.to_csv("injection_mead_results.csv", index=False); S.to_csv("injection_mead_summary.csv", index=False)
    print(S.round(3).to_string(index=False))

    # The same physics detector on ME-AD's real failures (no injection), against the simple detectors.
    rows = []
    for op in OPS:
        z, idx, n, cyc = raw[op]; tau = cyc[:, :, 1]; tr = idx < 20; nr = z["nrows"][idx]; L = int(np.bincount(z["nrows"]).argmax())
        base = np.median(tau[tr], 0); dq = np.median(cyc[tr, :, 0], 0); m, X = design(dq)
        base_fc = np.linalg.lstsq(X, base[m], rcond=None)[0][0]; F = fits[op[-1]]
        f_phys = feats(base[None] + (F["fc"] * np.sign(dq) + F["fv"] * dq)[None], base, dq, base_fc)[0]
        u = dict(t=(idx - (n - 1)).astype(float), X=feats(tau, base, dq, base_fc), features=FE, calib=(idx >= 20) & (idx < 500),
                 healthy=(idx >= 500) & (idx < n - 200), faulty=idx >= n - 50, t_ref=0.0)
        ux = dict(u, X=(nr - L).astype(float)[:, None], features=["extra"])
        for name, uu, det in [("physics matched filter", u, matched(f_phys, "p")), ("coulomb (rise)", u, B.single_feature("coulomb", +1)),
                              ("drift-robust distance, window 200", u, B.drift_robust(window=200)),
                              ("cycle time (extra samples)", ux, B.single_feature("extra", +1))]:
            r = B.score_unit(uu, det(uu)); rows.append(dict(op=op, detector=name, alarm_cycles_before_end=r["alarm_time"],
                                                           false_alarms=r["false_alarms"], auroc=r["auroc"]))
    T = pd.DataFrame(rows); T.to_csv("physics_filter_real_mead.csv", index=False)
    print(T.groupby("detector")[["alarm_cycles_before_end", "false_alarms", "auroc"]].median().round(4).to_string())


if __name__ == "__main__":
    main()
