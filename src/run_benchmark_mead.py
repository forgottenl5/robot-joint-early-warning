"""
Early-warning benchmark on ME-AD (Mitsubishi RV-7FM, joint 3 lubricant loss).

Reuses sim2real_mead.py for data download and features, and benchmark.py for scoring.
Units: the 8 Family 1 operations. Reference event: the end of each run.
Calibration: cycles 20-499. Healthy evaluation: cycle 500 to 200 cycles before the end.
AUROC also on ME-AD's own split (files 20-69 vs last 50).

Usage:  python run_benchmark_mead.py [cache_folder]
"""
import os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sim2real_mead as S
import benchmark as B

FEATS = ["coulomb_change", "viscous_change", "bin_0.05-0.3", "bin_0.3-0.8", "bin_0.8-1.5", "bin_1.5-4", "cycle_extra_samples"]


def main(seeds=5):
    os.makedirs(S.CACHE, exist_ok=True)
    url, size, ents = S.zip_index()
    raw = {op: S.fetch_op(op, url, size, ents) for op in S.OPS}
    real = {op: S.real_features(z) for op, z in raw.items()}
    units = [dict(name=op, t=-r["from_end"].astype(float), X=np.c_[r["F"], r["extra"]], features=FEATS,
                  calib=(r["idx"] >= 20) & (r["idx"] < 500), healthy=(r["idx"] >= 500) & (r["from_end"] > 200),
                  faulty=r["Fa"], t_ref=0.0) for op, r in real.items()]
    dets = [B.single_feature("coulomb_change"), B.single_feature("cycle_extra_samples"), B.two_sided("coulomb_change"),
            B.healthy_distance(), B.drift_robust()]
    fits = {V: S.fit_base_friction([S.first_cycles(raw[f"105{V}"]), S.first_cycles(raw[f"110{V}"])]) for V in "0123"}
    for k in range(seeds):
        sc = S.sim_scores_fit(real, fits, np.random.default_rng(100 + k))
        det = (lambda sc: (lambda u: sc[u["name"]]))(sc); det.__name__ = f"sim-trained jointsim v1 (seed {k})"
        dets.append(det)
    rows = []
    for det in dets:
        df = B.evaluate(units, det)
        au = [B.auroc(det(u)[real[u["name"]]["H"]], det(u)[u["faulty"]]) for u in units]
        rows.append(dict(detector=det.__name__, **B.summarize(df), auroc_mead_split=np.median(au)))
    T = pd.DataFrame(rows).set_index("detector")
    sim = T[T.index.str.startswith("sim-trained")]
    T = pd.concat([T[~T.index.str.startswith("sim-trained")],
                   pd.DataFrame([sim.median()], index=[f"sim-trained jointsim v1 (median of {seeds} seeds)"])])
    T.to_csv("benchmark_mead.csv"); print(T.round(3).to_string())


if __name__ == "__main__":
    main()
