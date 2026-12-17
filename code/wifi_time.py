#!/usr/bin/env python3
"""
2.4 GHz Wi-Fi band occupancy over time (Xiaolan: "a figure to show the Wi-Fi activities over time").

Same rule as Section III-F: per-sweep noise from the quietest 20 % of the band's bins
(linear mean), bin busy if > noise + 5 dB, band occupancy (FBO) = mean over bins.
Outputs, per node: occupancy per hour of day (UK local, mean over days) and per day,
plus pgfplots coordinate lines for the paper.

  python code/wifi_time.py --cache cache_wifi_sep --out results/wifi_time
"""
import argparse, os
import numpy as np
import pandas as pd
from analyse_band import load, noise_itu80_sweep, Q_STEP, Q_OFFSET, MISSING_CODE, SHORT

ap = argparse.ArgumentParser()
ap.add_argument("--cache", nargs="+", required=True)
ap.add_argument("--band", default="wifi24")
ap.add_argument("--margin", type=float, default=5.0)
ap.add_argument("--out", default="results/wifi_time")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

data = {}
for c in a.cache:
    for node, bands in load(c, [a.band]).items():
        data.setdefault(node, []).extend(bands.get(a.band, []))

rows = []
for node, parts in sorted(data.items()):
    for t, q, f, bk in parts:
        M = np.where(q == MISSING_CODE, np.nan, q.astype(np.float32) * Q_STEP + Q_OFFSET)
        N = noise_itu80_sweep(M)
        busy = (M > N + a.margin) & ~np.isnan(M)
        valid = (~np.isnan(M)).sum(1)
        fbo = np.where(valid > 0, 100.0 * busy.sum(1) / np.maximum(valid, 1), np.nan)
        t = pd.DatetimeIndex(t)
        t = (t.tz_convert("UTC") if t.tz is not None else t.tz_localize("UTC")).tz_convert("Europe/London")
        rows.append(pd.DataFrame({"node": SHORT.get(node, node), "t": t, "fbo": fbo}))
D = pd.concat(rows, ignore_index=True).dropna()
D["hour"] = D.t.dt.hour
D["day"] = D.t.dt.strftime("%Y-%m-%d")

overall = D.groupby("node").fbo.mean()
hour = D.groupby(["node", "hour"]).fbo.mean().unstack(0)
day = D.groupby(["node", "day"]).fbo.mean().unstack(0)
sweeps = D.groupby(["node", "hour"]).size().unstack(0)
pd.set_option("display.width", 200)
print("Overall FBO (%):\n", overall.round(2).to_string())
print("\nFBO by hour of day (UK local, %):\n", hour.round(2).to_string())
print("\nFBO by day (%):\n", day.round(2).to_string())
print("\nmin/max over hours (%):\n", pd.DataFrame({"min": hour.min(), "max": hour.max()}).round(2).to_string())
print("\nsweeps per hour of day:\n", sweeps.to_string())
hour.to_csv(os.path.join(a.out, "wifi_fbo_by_hour.csv")); day.to_csv(os.path.join(a.out, "wifi_fbo_by_day.csv"))
print("\npgfplots coordinates (hour of day):")
for n in hour.columns:
    print(f"% {n}\n\\addplot coordinates {{" + " ".join(f"({h},{v:.2f})" for h, v in hour[n].dropna().items()) + "};")
