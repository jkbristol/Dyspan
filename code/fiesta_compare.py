#!/usr/bin/env python3
"""
Balloon Fiesta: occupancy on event days vs normal days, with Aditya's ITU noise method.

For every node and band in the cache(s):
  * noise = ITU 80 % method per sweep (as in Aditya's code), occupied = power > noise + margin
  * band occupancy (FBO) per sweep, and the occupancy of one focus frequency (e.g. 122.48 MHz)
  * 15-minute timeline (only recorded sweeps count; gaps are not idle)
  * summary: launch windows on event days vs the same windows on normal days, and the rest of the day
  python fiesta_compare.py --cache ~/dyspan_itu/cache_airband_aug ~/dyspan_itu/cache_fiesta_aug \
      --event-days 2026-08-07 2026-08-08 2026-08-09 --out results/fiesta
"""
import argparse, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from analyse_band import load, noise_itu80_sweep, Q_STEP, Q_OFFSET, MISSING_CODE, SHORT
from rebin import rebin_parts

ap = argparse.ArgumentParser()
ap.add_argument("--cache", nargs="+", required=True)
ap.add_argument("--bands", nargs="+", default=None)
ap.add_argument("--event-days", nargs="+", required=True, help="YYYY-MM-DD, UK dates of the event")
ap.add_argument("--windows", default="05-08,17-20", help="launch windows, UTC hours start-end, comma separated")
ap.add_argument("--margin", type=float, default=5.0)
ap.add_argument("--focus", type=float, default=122.48, help="MHz; reported for bands that contain it")
ap.add_argument("--out", default="results/fiesta")
ap.add_argument("--rebin-khz", type=float, default=None, help="re-bin finer sweeps onto this spacing (e.g. 122.07) before the analysis")
ap.add_argument("--spacing-khz", type=float, default=None, help="keep only parts with this bin spacing (default: the most common spacing)")
ap.add_argument("--exclude-days", nargs="*", default=[], help="YYYY-MM-DD days dropped from both groups (e.g. the real Fiesta days when testing another weekend)")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
win = [tuple(int(x) for x in w.split("-")) for w in a.windows.split(",")]
event = set(a.event_days)

data = {}
for c in a.cache:
    for node, bands in load(c, a.bands).items():
        for b, parts in bands.items():
            data.setdefault((node, b), []).extend(parts)

tl_rows, sum_rows = [], []
for (node, b), parts in sorted(data.items()):
    if a.rebin_khz:
        parts = rebin_parts(parts, a.rebin_khz)
    bk = pd.Series([p[3] for p in parts]).round(1)
    if a.spacing_khz:
        keep = [p for p, k in zip(parts, bk) if abs(k - a.spacing_khz) <= 0.25 * a.spacing_khz]
    else:
        keep = [p for p, k in zip(parts, bk) if k == bk.mode()[0]]
    if not keep:
        print(f"[skip] {node} {b}: no parts with the requested spacing", flush=True); continue
    print(f"[spacing] {node} {b}: kept {sorted(set(round(p[3], 2) for p in keep))} kHz, dropped {sorted(set(round(p[3], 2) for p in parts) - set(round(p[3], 2) for p in keep))} kHz", flush=True)
    keys = sorted({int(round(f * 1000)) for p in keep for f in p[2]})
    col = {k: i for i, k in enumerate(keys)}; freqs = np.array(keys) / 1000
    fi = int(np.argmin(np.abs(freqs - a.focus))) if freqs[0] <= a.focus <= freqs[-1] else None
    frames = []
    for p in keep:
        M = np.full((p[1].shape[0], len(keys)), np.nan, dtype=np.float32)
        idx = [col[int(round(f * 1000))] for f in p[2]]
        q = p[1]
        M[:, idx] = q if q.dtype.kind == "f" else np.where(q == MISSING_CODE, np.nan, q.astype(np.float32) * Q_STEP + Q_OFFSET)
        t = pd.DatetimeIndex(p[0]); t = t.tz_convert("UTC") if t.tz is not None else t.tz_localize("UTC")
        N = noise_itu80_sweep(M)
        valid = ~np.isnan(M); occ = (M > N + a.margin) & valid
        df = pd.DataFrame({"t": t, "fbo": 100 * occ.sum(1) / np.maximum(valid.sum(1), 1)})
        if fi is not None:
            df["focus"] = np.where(valid[:, fi], 100.0 * occ[:, fi], np.nan)
        frames.append(df)
    d = pd.concat(frames).sort_values("t")
    d["local_day"] = d.t.dt.tz_convert("Europe/London").dt.strftime("%Y-%m-%d")
    d = d[~d.local_day.isin(set(a.exclude_days))]
    d["is_event"] = d.local_day.isin(event)
    d["in_win"] = np.zeros(len(d), bool)
    for h0, h1 in win:
        d["in_win"] |= (d.t.dt.hour >= h0) & (d.t.dt.hour < h1)
    q15 = d.set_index("t").resample("15min")
    tl = pd.DataFrame({"fbo_pct": q15.fbo.mean(), "sweeps": q15.fbo.count()})
    if fi is not None:
        tl["focus_fco_pct"] = q15.focus.mean()
    tl = tl.reset_index(); tl.insert(0, "band", b); tl.insert(0, "node", SHORT.get(node, node))
    tl_rows.append(tl)
    for name, m in [("launch windows", d.in_win), ("rest of day", ~d.in_win)]:
        r = dict(node=SHORT.get(node, node), band=b, period=name,
                 event_days=int(d[m & d.is_event].local_day.nunique()), normal_days=int(d[m & ~d.is_event].local_day.nunique()),
                 event_sweeps=int((m & d.is_event).sum()), normal_sweeps=int((m & ~d.is_event).sum()),
                 fbo_event_pct=round(float(d.fbo[m & d.is_event].mean()), 3), fbo_normal_pct=round(float(d.fbo[m & ~d.is_event].mean()), 3))
        if fi is not None:
            r.update(focus_mhz=round(float(freqs[fi]), 4),
                     focus_event_pct=round(float(d.focus[m & d.is_event].mean()), 3),
                     focus_normal_pct=round(float(d.focus[m & ~d.is_event].mean()), 3))
        sum_rows.append(r)
    print(f"[ok] {node} {b}: {len(keep)} days", flush=True)

TL = pd.concat(tl_rows); TL.to_csv(os.path.join(a.out, "fiesta_timeline_15min.csv"), index=False)
S = pd.DataFrame(sum_rows); S.to_csv(os.path.join(a.out, "fiesta_summary.csv"), index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 20)
print(S.to_string(index=False))

# daily profile: event days vs normal days, per band (one panel per node)
TL["local"] = pd.to_datetime(TL.t).dt.tz_convert("Europe/London")
TL["day"] = TL.local.dt.strftime("%Y-%m-%d"); TL["tod"] = TL.local.dt.hour + TL.local.dt.minute / 60
for b, g in TL.groupby("band"):
    val = "focus_fco_pct" if "focus_fco_pct" in g and g.focus_fco_pct.notna().any() else "fbo_pct"
    nodes = sorted(g.node.unique())
    fig, axs = plt.subplots(len(nodes), 1, figsize=(8, 2.2 * len(nodes)), dpi=200, squeeze=False, sharex=True)
    for ax, n in zip(axs[:, 0], nodes):
        gg = g[g.node == n]
        for lab, m, c in [("event days", gg.day.isin(event), "C3"), ("normal days", ~gg.day.isin(event), "C0")]:
            prof = gg[m].groupby("tod")[val].mean()
            ax.plot(prof.index, prof.values, color=c, lw=1.2, label=lab)
        for h0, h1 in win:
            ax.axvspan(h0 + 1, h1 + 1, color="0.85", zorder=0)   # UTC windows shown in BST (August)
        ax.set_title(n, fontsize=9); ax.set_ylabel("%"); ax.grid(alpha=0.3)
    axs[0, 0].legend(fontsize=7); axs[-1, 0].set_xlabel("Hour (UK local); shaded = launch windows")
    what = f"occupancy of the {a.focus:g} MHz bin" if val == "focus_fco_pct" else "band occupancy (FBO)"
    fig.suptitle(f"{b}: {what}, event vs normal days (ITU 80 % method, +{a.margin:g} dB)", fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, f"fig_fiesta_{b}.png")); plt.close(fig)
print(f"\nSaved {a.out}/fiesta_summary.csv, fiesta_timeline_15min.csv, fig_fiesta_<band>.png")
