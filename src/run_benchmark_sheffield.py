"""
Early-warning benchmark on the Sheffield AMRC accelerated wear test (KUKA KR16 L6, joint 3).
Data: University of Sheffield ORDA, figshare article 27368490 (CC BY 4.0); Moore & Sawyer 2024,
doi:10.1109/CASE59546.2024.10711629.

What it does
  1. Reads each monthly zip's index by HTTP range requests and streams only the selected recordings
     (every 3rd across the test, plus every recording in April 2023): ~1,900 recordings, ~160 GB read
     over the network, ~30 minutes. Features are written to a CSV as they arrive, so it can resume.
  2. Per recording, for joint 3's fingerprint motion at 10/50/100% speed: motor-current RMS, vibration
     RMS and kurtosis; temperatures of joint 3 and the enclosure.
  3. Scores detectors with benchmark.py.

Validity rules (documented, applied to every detector)
  - Recordings taken while joint 3 is not running the test (current RMS < 0.5 A at 100% speed or
    < 0.2 A at 10%) are dropped: an operator always knows whether the robot is running.
  - The README labels "healthy" until 2023-01-19 19:13, at the second cool-down, so the leak was
    likely noticed then rather than starting then. Alarms between the first cool-down (2023-01-09)
    and that label are reported as "uncertain", neither detection nor false alarm.
  - False alarms are counted from day 40 to the first cool-down; days 0-40 are calibration.
  - Alarm times are given against both the leak label and the drain (2023-04-20 16:32).
  - The capture window is a fixed length, so recording duration carries no timing information here.

Usage:  python run_benchmark_sheffield.py [cache_folder]
"""
import csv, io, os, re, struct, sys, urllib.request, zlib
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import benchmark as B

CACHE = sys.argv[1] if len(sys.argv) > 1 else "sheffield_cache"
FILES = {"2022-10": (50102328, 7500368070), "2022-11": (50106651, 47559069799), "2022-12": (50135130, 47641353823),
         "2023-01": (50142048, 49346062757), "2023-02": (50142957, 46272801823), "2023-03": (50189346, 35729285398),
         "2023-04": (50191722, 47815677109), "2023-05": (50215938, 27623377344), "2023-06": (50220432, 4018878547),
         "2023-07": (50222343, 13677617877), "2023-08": (50224575, 24015088843), "2023-09": (50602203, 24025311150),
         "2023-10": (50625126, 8205700196)}
URL = "https://ndownloader.figshare.com/files/{}"
SEGS = [(j, s) for j in ("Joint_2", "Joint_3") for s in ("Speed_10", "Speed_50", "Speed_100")]
COOL1, LEAK, DRAIN = pd.Timestamp("2023-01-09 16:13"), pd.Timestamp("2023-01-19 19:13"), pd.Timestamp("2023-04-20 16:32")


def _get(url, a, b):
    req = urllib.request.Request(url, headers={"Range": f"bytes={a}-{b}"})
    with urllib.request.urlopen(req, timeout=300) as r:
        return r.read()


def index_month(fid, size):
    url = URL.format(fid); tail = _get(url, size - 65536, size - 1)
    i = tail.rfind(b"PK\x05\x06"); n, cds, cdo = struct.unpack("<HII", tail[i + 10:i + 20])
    j = tail.rfind(b"PK\x06\x06")
    if j >= 0:
        n, cds, cdo = struct.unpack("<QQQ", tail[j + 32:j + 56])
    cd, p, out = _get(url, cdo, cdo + cds - 1), 0, []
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
        m = re.search(r"F_(\d{2})_(\w{3})_(\d{4})_(\d{2})_(\d{2})_(\d{2})\.mat$", name)
        if m and meth == 8:
            out.append(dict(t=datetime.strptime("_".join(m.groups()), "%d_%b_%Y_%H_%M_%S"), fid=fid, csize=csz, offset=lho))
        p += 46 + nl + el + cl
    return out


def features(rec):
    import scipy.io as sio
    url = URL.format(rec["fid"])
    try:
        lh = _get(url, rec["offset"], rec["offset"] + 29); nl, el = struct.unpack("<HH", lh[26:30]); st = rec["offset"] + 30 + nl + el
        m = sio.loadmat(io.BytesIO(zlib.decompress(_get(url, st, st + rec["csize"] - 1), -15)), squeeze_me=True, struct_as_record=False)
        v = m[[k for k in m if not k.startswith("__")][0]]; row = {"t": rec["t"].isoformat()}; rtd = []
        kurt = lambda x: float(np.mean((x - x.mean()) ** 4) / np.var(x) ** 2) if np.var(x) > 0 else np.nan
        for j, s in SEGS:
            g = getattr(getattr(v, j), s); c = np.atleast_2d(np.asarray(g.Curr, float)); a = np.atleast_2d(np.asarray(g.Acc, float))
            k = f"{j[-1]}_{s.split('_')[1]}"; rtd.append(np.atleast_2d(g.RTD))
            row[f"cur3_{k}"] = float(np.sqrt(np.mean(c[:, 1] ** 2)))
            row[f"acc3rms_{k}"] = float(np.sqrt(np.mean(np.sum((a[:, 3:6] - a[:, 3:6].mean(0)) ** 2, 1))))
            row[f"acc3kurt_{k}"] = float(np.mean([kurt(a[:, i]) for i in (3, 4, 5)]))
        R = np.vstack(rtd).mean(0); row.update(j2=R[0], j3=R[1], encl=R[2], err="")
        return row
    except Exception as e:
        return {"t": rec["t"].isoformat(), "err": repr(e)[:120]}


def extract():
    os.makedirs(CACHE, exist_ok=True); out = os.path.join(CACHE, "sheffield_features.csv")
    recs = sorted([r for fid, size in FILES.values() for r in index_month(fid, size)], key=lambda r: r["t"])
    sel = [r for i, r in enumerate(recs) if i % 3 == 0 or (r["t"].year == 2023 and r["t"].month == 4)]
    done = set(pd.read_csv(out).t) if os.path.exists(out) else set()
    todo = [r for r in sel if r["t"].isoformat() not in done]
    print(f"{len(sel)} recordings selected, {len(todo)} to fetch", flush=True)
    rows = []
    with ThreadPoolExecutor(8) as ex:
        for n, fut in enumerate(as_completed([ex.submit(features, r) for r in todo]), 1):
            rows.append(fut.result())
            if n % 100 == 0 or n == len(todo):
                pd.DataFrame(rows).to_csv(out, mode="a", header=not os.path.exists(out), index=False); rows = []
                print(f"{n}/{len(todo)}", flush=True)
    return pd.read_csv(out, parse_dates=["t"])


def main():
    d = extract()
    d = d[d.err.isna() | (d.err == "")].sort_values("t").reset_index(drop=True)
    d = d[(d.cur3_3_100 >= 0.5) & (d.cur3_3_10 >= 0.2)].reset_index(drop=True)
    d["dT3"] = d.j3 - d.encl; t0 = d.t.iloc[0]; d["h"] = (d.t - t0).dt.total_seconds() / 3600
    t_leak = (LEAK - t0).total_seconds() / 3600; t_drain = (DRAIN - t0).total_seconds() / 3600
    FE = [f"{k}_3_{s}" for k in ("cur3", "acc3rms", "acc3kurt") for s in ("10", "50", "100")] + ["dT3"]
    X = d[FE].values.astype(float)
    calib = (d.h < 40 * 24).values; healthy = ((d.h >= 40 * 24) & (d.t < COOL1)).values; faulty = (d.t >= LEAK).values
    warm = (d.j3 >= 39.5).values
    dets = [B.two_sided("cur3_3_10"), B.two_sided("cur3_3_100"), B.two_sided("dT3"), B.two_sided("acc3rms_3_100"),
            B.two_sided("acc3kurt_3_100"), B.healthy_distance(), B.drift_robust(window=200)]
    rows = []
    for warm_only in (False, True):
        Xu = X.copy()
        if warm_only:
            Xu[~warm] = np.nan
        u = dict(t=d.h.values, X=Xu, features=FE, calib=calib, healthy=healthy, faulty=faulty, t_ref=t_leak)
        for det in dets:
            r = B.score_unit(u, det(u))
            at = t0 + pd.Timedelta(hours=r["alarm_time"] + t_leak) if np.isfinite(r["alarm_time"]) else pd.NaT
            rows.append(dict(detector=det.__name__, readings="warm only" if warm_only else "all running",
                             alarm_date=at.strftime("%Y-%m-%d") if pd.notna(at) else "none",
                             days_vs_leak_label=r["alarm_time"] / 24, days_vs_drain=(r["alarm_time"] + t_leak - t_drain) / 24,
                             uncertain_window=bool(pd.notna(at) and COOL1 <= at < LEAK),
                             false_alarms=r["false_alarms"], auroc=r["auroc"]))
    T = pd.DataFrame(rows); T.to_csv("benchmark_sheffield.csv", index=False); print(T.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
