#!/usr/bin/env python3
"""
Step A - extract one frequency (or a narrow band) from JOINER NSF daily sweep files.

For every sweep (row) in each file it reads the power at the bins nearest the
target frequency and stores the max across those bins, plus the timestamp.
Results are cached as small .npz files so the analysis step is fast.

Usage (Balloon Fiesta example):
  python extract_channel.py --freq 122.488 --halfbins 1 \
      --nodes Bristol-M-Shed Bristol-Bristol-Digital-Futures-Institute \
              Bristol-HH-Wills-Physics-Laboratory Belfast-Computer-Science-Building \
      --start 2026-08-04 --end 2026-08-12 --out cache_122488
"""
import argparse, glob, os, sys, time
from datetime import date, timedelta
import numpy as np
import pandas as pd
import h5py

ROOT = "/mnt/Storageserver/Data/Mission-Manager-Server/Default_sweep_mission/continuous_data"


def find_file(root, node, d):
    pat = os.path.join(root, node, f"{d:%Y}", f"{d:%m}", f"{d:%d}",
                       f"sweep_sweepdata_*_{node}_{d:%Y-%m-%d}.h5")
    hits = [h for h in glob.glob(pat) if not os.path.basename(h).startswith(".")]
    return hits[0] if hits else None


def to_mhz(x):
    """Frequencies may be stored in Hz; convert to MHz."""
    x = np.asarray(x, dtype=float)
    return x / 1e6 if np.nanmedian(x) > 1e5 else x


def decode_times(ts):
    ts = [t.decode() if isinstance(t, (bytes, bytearray)) else str(t) for t in ts]
    return pd.to_datetime(ts, utc=True, format="mixed")


def extract(fn, freq_mhz, halfbins):
    with h5py.File(fn, "r") as f:
        c = f["columns"]
        start = to_mhz(c["start_frequency"][:])
        end = to_mhz(c["end_frequency"][:])
        nlen = c["values_length"][:] if "values_length" in c else f["arrays/values_length"][:]
        nlen = np.asarray(nlen, dtype=int)
        rbw = np.asarray(c["resolution_bandwidth"][:], dtype=float)
        t = decode_times(c["timestamp"][:])
        vals = f["arrays/values"]
        nrows = vals.shape[0]

        p = np.full(nrows, np.nan, dtype=np.float32)
        step_out = np.full(nrows, np.nan)
        # Sweep settings can change within a file -> handle each distinct config.
        cfg = np.round(start, 4) * 1e9 + np.round(end, 4) * 1e2 + nlen
        for key in np.unique(cfg):
            rows = np.where(cfg == key)[0]
            s, e, n = start[rows[0]], end[rows[0]], nlen[rows[0]]
            if n < 2 or not (s <= freq_mhz <= e):
                continue
            step = (e - s) / (n - 1)
            i = int(round((freq_mhz - s) / step))
            lo, hi = max(i - halfbins, 0), min(i + halfbins + 1, n)
            r0, r1 = rows.min(), rows.max() + 1          # contiguous block read
            block = vals[r0:r1, lo:hi]
            sel = rows - r0
            p[rows] = np.nanmax(block[sel], axis=1)
            step_out[rows] = step
        meta = dict(fn=fn, node=str(f.attrs.get("node_name", "")),
                    date=str(f.attrs.get("date", "")),
                    bin_khz=float(np.nanmedian(step_out) * 1e3) if np.isfinite(step_out).any() else np.nan,
                    rbw_hz=float(np.nanmedian(rbw)),
                    n_configs=int(len(np.unique(cfg))), rows=nrows)
    return t, p, meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--freq", type=float, required=True, help="target frequency, MHz")
    ap.add_argument("--halfbins", type=int, default=1, help="bins either side to include")
    ap.add_argument("--nodes", nargs="+", required=True)
    ap.add_argument("--start", required=True)
    ap.add_argument("--end", required=True)
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--out", default="cache")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    d0, d1 = date.fromisoformat(a.start), date.fromisoformat(a.end)
    summary = []
    for node in a.nodes:
        d = d0
        while d <= d1:
            fn = find_file(a.root, node, d)
            outp = os.path.join(a.out, f"{node}_{d}.npz")
            if fn is None:
                print(f"[skip] {node} {d}: no file")
            elif os.path.exists(outp):
                print(f"[cached] {node} {d}")
            else:
                t0 = time.time()
                t, p, m = extract(fn, a.freq, a.halfbins)
                np.savez_compressed(outp, t=t.values.astype("datetime64[ms]"), p=p,
                                    freq=a.freq, **{k: v for k, v in m.items() if k != "fn"})
                ok = np.isfinite(p).sum()
                print(f"[done] {node} {d}: {m['rows']} sweeps, {ok} with target freq, "
                      f"bin {m['bin_khz']:.1f} kHz, RBW {m['rbw_hz']/1e3:.1f} kHz, "
                      f"configs {m['n_configs']}, {time.time()-t0:.0f}s")
                summary.append(m)
            d += timedelta(days=1)
    if summary:
        pd.DataFrame(summary).to_csv(os.path.join(a.out, "extract_log.csv"), index=False)


if __name__ == "__main__":
    sys.exit(main())
