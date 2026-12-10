"""
Sim-to-real test of jointsim on the public ME-AD dataset (doi:10.5281/zenodo.20817530, CC BY-SA 4.0).

What it does
  1. Downloads only the 8 Family 1 CSV folders of ME-AD.zip by HTTP range requests (~2.3 GB),
     keeping joint 3 (faulty) and joint 2 (control) signals.
  2. Builds identical friction features for real and simulated cycles: change versus the
     first 20 real cycles, as % of the baseline Coulomb term, overall and in 4 speed bins.
  3. v1 simulator: per path layout, fits Coulomb and viscous friction to the first 20 real cycles
     (healthy only; Stribeck term is not identifiable from these paths), applies Paper B's viscous
     temperature effect and a randomized wear shape. v0 (borrowed Paper B shape through an assumed
     gear ratio) and the textbook uniform-Coulomb fault are kept for comparison.
     Trains detectors on simulated cycles only (plus the first 20 real cycles for scaling),
     then scores real cycles: healthy = files 20-69, faulty = last 50 files of each operation,
     as in ME-AD's own task design.
  4. Reports AUROC and alarm lead time (cycles before the end at the first alarm sustained
     for 3 cycles; threshold = 99th percentile of scores on files 20-499).

Usage:  python sim2real_mead.py [cache_folder]
"""
import io, json, os, re, struct, sys, urllib.request, zlib
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from jointsim import friction, coulomb_reference, PAPER_B
PAPER_ALPHA = PAPER_B["alpha"]

RECORD = "https://zenodo.org/api/records/20817531"
OPS = ["1050", "1051", "1052", "1053", "1100", "1101", "1102", "1103"]
COLS = [2, 8, 14, 20, 26, 32, 1, 7, 13, 19, 25, 31]   # joint 3 then joint 2: q, dq, ddq, tau, tau_model, tau_ext
BINS = [0.05, 0.3, 0.8, 1.5, 4.0]
CACHE = sys.argv[1] if len(sys.argv) > 1 else "mead_cache"


# ---------------------------------------------------------------- data
def _get(url, a, b):
    req = urllib.request.Request(url, headers={"Range": f"bytes={a}-{b}"})
    with urllib.request.urlopen(req, timeout=600) as r:
        return r.read()


def zip_index():
    with urllib.request.urlopen(RECORD, timeout=60) as r:
        f = json.load(r)["files"][0]
    url, size = f["links"]["self"], f["size"]
    tail = _get(url, size - 65536, size - 1)
    i = tail.rfind(b"PK\x05\x06"); n, cds, cdo = struct.unpack("<HII", tail[i + 10:i + 20])
    j = tail.rfind(b"PK\x06\x06")
    if j >= 0:
        n, cds, cdo = struct.unpack("<QQQ", tail[j + 32:j + 56])
    cd, p, ents = _get(url, cdo, cdo + cds - 1), 0, []
    while p < len(cd) and cd[p:p + 4] == b"PK\x01\x02":
        meth, = struct.unpack("<H", cd[p + 10:p + 12]); csz, usz = struct.unpack("<II", cd[p + 20:p + 28])
        nl, el, cl = struct.unpack("<HHH", cd[p + 28:p + 34]); lho, = struct.unpack("<I", cd[p + 42:p + 46])
        name = cd[p + 46:p + 46 + nl].decode("utf-8", "replace"); ex, q = cd[p + 46 + nl:p + 46 + nl + el], 0
        while q < len(ex):
            hid, hl = struct.unpack("<HH", ex[q:q + 4]); body = ex[q + 4:q + 4 + hl]
            if hid == 1:
                vals = list(struct.unpack("<" + "Q" * (len(body) // 8), body[:len(body) // 8 * 8])); k = 0
                if usz == 0xFFFFFFFF: usz = vals[k]; k += 1
                if csz == 0xFFFFFFFF: csz = vals[k]; k += 1
                if lho == 0xFFFFFFFF: lho = vals[k]; k += 1
            q += 4 + hl
        ents.append(dict(name=name, method=meth, csize=csz, offset=lho)); p += 46 + nl + el + cl
    return url, size, ents


def fetch_op(op, url, size, ents):
    path = os.path.join(CACHE, f"{op}.npz")
    if os.path.exists(path):
        return np.load(path)
    es = sorted([e for e in ents if e["name"].startswith(f"ME-AD/CSV/{op}_CSV/") and e["name"].endswith(".csv")], key=lambda e: e["offset"])
    lo = es[0]["offset"]; blob = _get(url, lo, min(es[-1]["offset"] + 1054 + es[-1]["csize"], size - 1))
    arrays, starts, nrows = [], [], []
    for e in es:
        o = e["offset"] - lo; nl, el = struct.unpack("<HH", blob[o + 26:o + 30]); s = o + 30 + nl + el
        raw = blob[s:s + e["csize"]]; txt = zlib.decompress(raw, -15) if e["method"] == 8 else raw
        try:
            a = np.loadtxt(io.BytesIO(txt), delimiter=",", dtype=np.float32, ndmin=2)
        except ValueError:
            continue
        if a.shape[1] < 36 or a.shape[0] < 50:
            continue
        arrays.append(a[:, COLS]); nrows.append(a.shape[0]); starts.append(int(re.search(r"\((\d+)-\d+\)\.csv$", e["name"]).group(1)))
    order = np.argsort(starts)
    np.savez_compressed(path, data=np.concatenate([arrays[i] for i in order]), nrows=np.array(nrows)[order], start=np.array(starts)[order])
    return np.load(path)


# ---------------------------------------------------------------- features (identical for real and simulated cycles)
def design(dq):
    m = np.abs(dq) > 0.05
    return m, np.column_stack([np.sign(dq[m]), dq[m], np.ones(m.sum())])


def feats(cyc, base, dq, base_fc):
    m, X = design(dq); dt = cyc[:, m] - base[None, m]
    coef = np.linalg.lstsq(X, dt.T, rcond=None)[0]; a = np.abs(dq[m]); sg = np.sign(dq[m])
    sb = [np.mean(dt[:, (a >= lo) & (a < hi)] * sg[(a >= lo) & (a < hi)], axis=1) if ((a >= lo) & (a < hi)).any() else np.zeros(len(cyc))
          for lo, hi in zip(BINS[:-1], BINS[1:])]
    return 100 * np.column_stack([coef[0], coef[1], *sb]) / base_fc


def real_features(z):
    nr, d = z["nrows"], z["data"]; cuts = np.r_[0, np.cumsum(nr)]; L = int(np.bincount(nr).argmax())
    idx = np.where(np.abs(nr - L) <= 20)[0]
    rs = lambda a: np.column_stack([np.interp(np.linspace(0, 1, L), np.linspace(0, 1, len(a)), a[:, k]) for k in (1, 3)])
    cyc = np.stack([rs(d[cuts[i]:cuts[i + 1]].astype(float)) for i in idx])
    tr = idx < 20; base = np.median(cyc[tr, :, 1], 0); dq = np.median(cyc[tr, :, 0], 0)
    m, X = design(dq); base_fc = np.linalg.lstsq(X, base[m], rcond=None)[0][0]
    n = len(nr); F = feats(cyc[:, :, 1], base, dq, base_fc)
    return dict(dq=dq, F=F, idx=idx, from_end=n - 1 - idx, extra=nr[idx] - L, train=F[tr],
                H=(idx >= 20) & (idx < 70), Fa=idx >= n - 50, calib=(idx >= 20) & (idx < 500))


# ---------------------------------------------------------------- simulation and detectors
def simulate(r, n, kind, rng, gear=100.0, load=0.3, xi_ref=45.0, xi_spread=10.0, drift=(-0.20, 0.08), wear=(2, 50), noise_rel=0.0):
    dq = r["dq"]; v = gear * dq; c = coulomb_reference(load); base = friction(v, load, xi_ref, 0.0)
    m, X = design(dq); base_fc = np.linalg.lstsq(X, base[m], rcond=None)[0][0]; out = []
    for _ in range(n):
        xi = xi_ref + rng.uniform(-xi_spread, xi_spread); dr = rng.uniform(*drift)
        if kind == "healthy":
            f = (1 + dr) * friction(v, load, xi, 0.0)
        elif kind == "paperB":
            f = (1 + dr) * friction(v, load, xi, rng.uniform(*wear))
        else:   # textbook shortcut: raise Coulomb friction evenly at all speeds
            f = (1 + dr) * friction(v, load, xi, 0.0) + rng.uniform(0.05, 0.6) * base_fc * np.sign(v)
        out.append(f + noise_rel * c * rng.standard_normal(len(v)))
    return feats(np.array(out), base, dq, base_fc)


def noise_for(r, gear, rng):
    target = np.std(r["train"][:, 0]); lo, hi = 0.0, 3.0
    for _ in range(16):
        mid = (lo + hi) / 2; s = simulate(r, 60, "healthy", rng, gear=gear, xi_spread=0, drift=(0, 0), noise_rel=mid)
        lo, hi = (mid, hi) if np.std(s[:, 0]) < target else (lo, mid)
    return (lo + hi) / 2


def logreg(X, y, l2=1e-2, it=3000, lr=0.1):
    w = np.zeros(X.shape[1] + 1); Xb = np.c_[X, np.ones(len(X))]
    for _ in range(it):
        p = 1 / (1 + np.exp(-Xb @ w)); w -= lr * (Xb.T @ (p - y) / len(y) + l2 * np.r_[w[:-1], 0])
    return w


def sim_scores(real, variant, rng, gear=100.0, n=400):
    Xs, ys, sc = [], [], {}
    for op, r in real.items():
        mu, sd = np.median(r["train"], 0), np.std(r["train"], 0) + 1e-9; sc[op] = (mu, sd)
        kw = dict(gear=gear, noise_rel=noise_for(r, gear, rng))
        if variant != "calibrated physics":
            kw.update(xi_spread=0.0, drift=(0.0, 0.0))
        H = simulate(r, n, "healthy", rng, **kw)
        Fa = simulate(r, n, "uniform" if variant == "uniform Coulomb fault" else "paperB", rng, **kw)
        Xs += [(H - mu) / sd, (Fa - mu) / sd]; ys += [np.zeros(n), np.ones(n)]
    w = logreg(np.vstack(Xs), np.concatenate(ys))
    return {op: np.c_[(r["F"] - sc[op][0]) / sc[op][1], np.ones(len(r["F"]))] @ w for op, r in real.items()}


# ---------------------------------------------------------------- v1: base friction fitted on healthy cycles, wear shape randomized
def first_cycles(z, n=20):
    nr, d = z["nrows"], z["data"]; cuts = np.r_[0, np.cumsum(nr)]; L = int(np.bincount(nr).argmax())
    rs = lambda a: np.column_stack([np.interp(np.linspace(0, 1, L), np.linspace(0, 1, len(a)), a[:, k]) for k in range(4)])
    return np.stack([rs(d[cuts[i]:cuts[i + 1]].astype(float)) for i in range(n) if abs(nr[i] - L) <= 20])


def fit_base_friction(cycs):
    """Fit torque = gravity polynomial in q + inertia + Coulomb + Stribeck + viscous, friction terms >= 0,
    over healthy cycles of one path layout (its 50% and 100% speed runs pooled). On ME-AD's paths the
    Stribeck term is not identifiable (it fits at ~0 for any Stribeck speed), so only Coulomb and viscous are kept."""
    from scipy.optimize import lsq_linear
    q, dq, ddq, tau = (np.concatenate([c[:, :, k].ravel() for c in cycs]) for k in range(4))
    m = np.abs(dq) > 0.02; qn = (q - q.mean()) / q.std(); a = PAPER_ALPHA
    G = np.column_stack([qn ** k for k in range(4)] + [ddq]); best = None
    for vs in np.geomspace(0.01, 1.0, 100):
        X = np.column_stack([G, np.sign(dq), np.sign(dq) * np.exp(-(np.abs(dq) / vs) ** a), dq])[m]
        r = lsq_linear(X, tau[m], bounds=([-np.inf] * 5 + [0, 0, 0], [np.inf] * 8))
        if best is None or r.cost < best[0]:
            best = (r.cost, r.x)
    return dict(fc=best[1][5], fv=best[1][7])


def visc_temp_ratio(xi, xi_ref=45.0):
    from jointsim import PAPER_B as p
    f = lambda x: p["fv0"] + p["fvxi"] * np.exp(-x / p["xiVo"])
    return f(xi) / f(xi_ref)


def simulate_fit(r, F, n, kind, rng, xi_spread=10.0, drift=(-0.20, 0.08), noise=0.0):
    dq = r["dq"]; a = np.abs(dq); sg = np.sign(dq); base = F["fc"] * sg + F["fv"] * dq
    m, X = design(dq); base_fc = np.linalg.lstsq(X, base[m], rcond=None)[0][0]; out = []
    for _ in range(n):
        xi = 45.0 + rng.uniform(-xi_spread, xi_spread); dr = rng.uniform(*drift)
        f = (1 + dr) * (F["fc"] * sg + F["fv"] * visc_temp_ratio(xi) * dq)
        if kind == "fault":   # unidentifiable wear shape: randomized low-speed bump plus Coulomb rise
            amp = rng.uniform(0.05, 1.0) * F["fc"]; vs = np.exp(rng.uniform(np.log(0.05), np.log(2.0)))
            f = f + sg * (amp * np.exp(-(a / vs) ** PAPER_ALPHA) + rng.uniform(0.0, 0.5) * F["fc"])
        out.append(f + noise * F["fc"] * rng.standard_normal(len(dq)))
    return feats(np.array(out), base, dq, base_fc)


def sim_scores_fit(real, fits, rng, nuisance=True, n=400):
    Xs, ys, sc = [], [], {}
    for op, r in real.items():
        F = fits[op[-1]]; mu, sd = np.median(r["train"], 0), np.std(r["train"], 0) + 1e-9; sc[op] = (mu, sd)
        target, lo, hi = np.std(r["train"][:, 0]), 0.0, 5.0
        for _ in range(16):
            mid = (lo + hi) / 2; s = simulate_fit(r, F, 60, "healthy", rng, xi_spread=0, drift=(0, 0), noise=mid)
            lo, hi = (mid, hi) if np.std(s[:, 0]) < target else (lo, mid)
        kw = dict(noise=(lo + hi) / 2)
        if not nuisance:
            kw.update(xi_spread=0.0, drift=(0.0, 0.0))
        H = simulate_fit(r, F, n, "healthy", rng, **kw); Fa = simulate_fit(r, F, n, "fault", rng, **kw)
        Xs += [(H - mu) / sd, (Fa - mu) / sd]; ys += [np.zeros(n), np.ones(n)]
    w = logreg(np.vstack(Xs), np.concatenate(ys))
    return {op: np.c_[(r["F"] - sc[op][0]) / sc[op][1], np.ones(len(r["F"]))] @ w for op, r in real.items()}


def auroc(h, f):
    rk = pd.Series(np.r_[h, f]).rank().values
    return (rk[len(h):].sum() - len(f) * (len(f) + 1) / 2) / (len(h) * len(f))


def lead(r, s, k=3):
    thr = np.quantile(s[r["calib"]], 0.99); above = (s > thr) & (r["idx"] >= 500)
    run = np.convolve(above.astype(int), np.ones(k, int), "full")[:len(above)] >= k
    if not run.any():
        return np.nan, np.nan
    first = np.argmax(run) - (k - 1)
    return r["from_end"][first], np.mean((s > thr)[(r["idx"] >= 500) & (r["from_end"] > 100)])


def main():
    os.makedirs(CACHE, exist_ok=True)
    url, size, ents = zip_index()
    raw = {op: fetch_op(op, url, size, ents) for op in OPS}
    real = {op: real_features(z) for op, z in raw.items()}
    fits = {V: fit_base_friction([first_cycles(raw[f"105{V}"]), first_cycles(raw[f"110{V}"])]) for V in "0123"}
    print("fitted base friction per layout (torque units):", {V: {k: round(float(x), 2) for k, x in f.items()} for V, f in fits.items()})
    rng = np.random.default_rng(7)
    scores = {"v1: fitted base + randomized wear": sim_scores_fit(real, fits, rng),
              "v1 without temperature/drift variation": sim_scores_fit(real, fits, rng, nuisance=False)}
    scores.update({f"v0: {v}": sim_scores(real, v, rng) for v in ("calibrated physics", "no nuisance", "uniform Coulomb fault")})
    for g in (50.0, 150.0):
        scores[f"v0: calibrated physics, gear {int(g)}"] = sim_scores(real, "calibrated physics", rng, gear=g)
    scores["healthy-only distance (no sim)"] = {op: np.sqrt((((r["F"] - np.median(r["train"], 0)) / (np.std(r["train"], 0) + 1e-9)) ** 2).sum(1)) for op, r in real.items()}
    scores["Coulomb change alone (no sim)"] = {op: r["F"][:, 0] for op, r in real.items()}
    scores["cycle length (no sim)"] = {op: r["extra"].astype(float) for op, r in real.items()}
    rows = []
    for name, sc in scores.items():
        au = [auroc(sc[op][r["H"]], sc[op][r["Fa"]]) for op, r in real.items()]
        ld = [lead(r, sc[op]) for op, r in real.items()]
        rows.append(dict(method=name, auroc_median=np.median(au), auroc_min=np.min(au),
                         lead_median=np.nanmedian([x[0] for x in ld]), lead_min=np.nanmin([x[0] for x in ld]),
                         lead_max=np.nanmax([x[0] for x in ld]), false_alarm_rate=np.nanmedian([x[1] for x in ld]),
                         paths_alarm_over_200_early=int(np.sum([x[0] > 200 for x in ld if not np.isnan(x[0])]))))
    T = pd.DataFrame(rows).set_index("method"); T.to_csv("sim2real_results.csv"); print(T.round(3).to_string())


if __name__ == "__main__":
    main()
