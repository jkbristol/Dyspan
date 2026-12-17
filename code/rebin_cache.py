#!/usr/bin/env python3
"""
Make a copy of a band cache in which every day is on the same 122.07 kHz grid.

Days recorded with 61.04 kHz bins (before 13 Aug 2026) are re-binned with rebin.rebin_db:
each 122 kHz bin is the overlap-weighted LINEAR (mW) mean of the 61 kHz bins it covers,
so a narrowband signal no longer has the ~3 dB SNR advantage of the finer bins.
Days already at 122.07 kHz are copied unchanged. The input cache is not modified.
Power is stored with the same 0.5 dB codes as the original cache.

  python code/rebin_cache.py --cache ~/dyspan/cache_all --out cache_all_mean122
"""
import argparse, glob, os
import numpy as np

from analyse_band import Q_STEP, Q_OFFSET, MISSING_CODE
from rebin import rebin_db, to_db

ap = argparse.ArgumentParser()
ap.add_argument("--cache", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--target-khz", type=float, default=122.07)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
tol = 0.25 * a.target_khz


def quant(x):
    q = np.clip(np.round((x - Q_OFFSET) / Q_STEP), 1, 255)
    return np.where(np.isnan(x), MISSING_CODE, q).astype(np.uint8)


files = sorted(glob.glob(os.path.join(a.cache, "*.npz")))

# pass 1: the 122 kHz grid of each node and band (union of bin centres of the 122 kHz days)
grid = {}
for fn in files:
    z = np.load(fn, allow_pickle=True)
    if abs(float(z["bin_khz"]) - a.target_khz) <= tol:
        node = str(z["node"])
        for k in z.files:
            if k.endswith("__f"):
                grid.setdefault((node, k[:-3]), set()).update(int(round(f * 1000)) for f in z[k])

# pass 2: copy or re-bin each file
for fn in files:
    z = np.load(fn, allow_pickle=True)
    node, bk = str(z["node"]), float(z["bin_khz"])
    out = {k: z[k] for k in z.files}
    if abs(bk - a.target_khz) <= tol:
        action = "copied"
    elif bk < a.target_khz:
        for k in z.files:
            if not k.endswith("__q"):
                continue
            b = k[:-3]; f = np.asarray(z[b + "__f"], float)
            if (node, b) in grid:
                g = np.array(sorted(grid[(node, b)])) / 1000.0
            else:
                g = np.arange(f.min(), f.max() + 1e-9, a.target_khz / 1000.0)
            g = g[(g >= f.min()) & (g <= f.max())]
            out[k] = quant(rebin_db(to_db(z[k]), f, bk, g, a.target_khz))
            out[b + "__f"] = g
        out["bin_khz"] = a.target_khz
        out["native_bin_khz"] = bk
        out["rebin"] = "linear mean, overlap-weighted"
        action = f"re-binned {bk:.2f} -> {a.target_khz:.2f} kHz"
    else:
        raise SystemExit(f"{fn}: {bk} kHz is coarser than the target")
    np.savez_compressed(os.path.join(a.out, os.path.basename(fn)), **out)
    print(f"[{action}] {os.path.basename(fn)}", flush=True)
print(f"Done: {len(files)} files -> {a.out}")
