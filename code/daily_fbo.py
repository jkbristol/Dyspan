#!/usr/bin/env python3
"""Reviewer check: does band occupancy jump when the bin spacing changed on 13 Aug 2026?
Daily FBO (ITU per-sweep noise, 5 dB) per node and band, plus the mean before and after the change.
  python code/daily_fbo.py --cache ~/dyspan/cache_all --bands vhf_high_base uhf_pmr airband
"""
import argparse, numpy as np, pandas as pd
from analyse_band import load, noise_itu80_sweep, Q_STEP, Q_OFFSET, MISSING_CODE, SHORT
from rebin import rebin_parts
ap = argparse.ArgumentParser(); ap.add_argument("--cache", required=True)
ap.add_argument("--bands", nargs="+", required=True); ap.add_argument("--margin", type=float, default=5.0)
ap.add_argument("--change", default="2026-08-13")
ap.add_argument("--rebin-khz", type=float, default=None, help="re-bin finer sweeps onto this spacing (e.g. 122.07)")
ap.add_argument("--out", default="results/daily_fbo.csv"); a = ap.parse_args()
rows = []
for node, bands in load(a.cache, a.bands).items():
    for b, parts in bands.items():
        if a.rebin_khz:
            parts = rebin_parts(parts, a.rebin_khz)
        for t, q, f, bk in parts:
            M = q if q.dtype.kind == "f" else np.where(q == MISSING_CODE, np.nan, q.astype(np.float32) * Q_STEP + Q_OFFSET)
            N = noise_itu80_sweep(M); valid = ~np.isnan(M); occ = (M > N + a.margin) & valid
            day = pd.DatetimeIndex(t).tz_convert("Europe/London").strftime("%Y-%m-%d")
            df = pd.DataFrame({"day": day, "busy": occ.sum(1), "valid": valid.sum(1)}).groupby("day").sum()
            for d, r in df.iterrows():
                rows.append(dict(node=SHORT.get(node, node), band=b, day=d, fbo=100 * r.busy / max(r.valid, 1)))
D = pd.DataFrame(rows).groupby(["node", "band", "day"]).fbo.mean().reset_index()
D["period"] = np.where(D.day < a.change, "before", "after")
S = D.groupby(["band", "node", "period"]).fbo.agg(["mean", "std", "count"]).round(3).unstack("period")
print(S.to_string())
D.to_csv(a.out, index=False); print(f"\nSaved {a.out}")
