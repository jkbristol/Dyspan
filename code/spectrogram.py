#!/usr/bin/env python3
"""
Spectrogram of a narrow frequency range at one node, for a time window on chosen days, to see
what a transmission looks like (Simon Cotton: BDFI activity near 122.48 MHz at 04:00-06:00).

For each day: received power (dBm) per sweep and bin, and the ITU busy map (power > per-sweep
noise of the WHOLE band + margin, the same rule as the paper). Also prints, per day, the bins
that are busy, how long the busy runs last (bursts vs a steady carrier), and their power.
Times are UK local. Uses the band cache as it is (no re-binning).

  python code/spectrogram.py --cache cache_airband_aug --node Bristol-Bristol-Digital-Futures-Institute \
      --band airband --fmin 121.5 --fmax 123.5 --hours 3-7 --out results/spectrogram_bdfi
"""
import argparse, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from analyse_band import load, noise_itu80_sweep, Q_STEP, Q_OFFSET, MISSING_CODE

ap = argparse.ArgumentParser()
ap.add_argument("--cache", nargs="+", required=True)
ap.add_argument("--node", required=True)
ap.add_argument("--band", default="airband")
ap.add_argument("--fmin", type=float, default=121.5)
ap.add_argument("--fmax", type=float, default=123.5)
ap.add_argument("--hours", default="3-7", help="UK local hours start-end")
ap.add_argument("--days", nargs="*", default=None, help="YYYY-MM-DD UK days (default: all days in the cache)")
ap.add_argument("--exclude-days", nargs="*", default=["2026-08-07", "2026-08-08", "2026-08-09"])
ap.add_argument("--margin", type=float, default=5.0)
ap.add_argument("--min-fco", type=float, default=0.5, help="list bins busy at least this %% of the window")
ap.add_argument("--out", default="results/spectrogram")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
h0, h1 = (int(x) for x in a.hours.split("-"))

parts = []
for c in a.cache:
    parts += load(c, [a.band]).get(a.node, {}).get(a.band, [])
if not parts:
    raise SystemExit(f"no {a.band} data for {a.node} in {a.cache}")

days = {}
for t, q, f, bk in parts:
    M = np.where(q == MISSING_CODE, np.nan, q.astype(np.float32) * Q_STEP + Q_OFFSET)
    N = noise_itu80_sweep(M)                                  # whole band, per sweep (paper's rule)
    busy = (M > N + a.margin) & ~np.isnan(M)
    t = pd.DatetimeIndex(t)
    t = (t.tz_convert("UTC") if t.tz is not None else t.tz_localize("UTC")).tz_convert("Europe/London")
    f = np.asarray(f, float)
    cols = (f >= a.fmin) & (f <= a.fmax)
    for d in sorted(set(t.strftime("%Y-%m-%d"))):
        if (a.days and d not in a.days) or d in a.exclude_days:
            continue
        r = (t.strftime("%Y-%m-%d") == d) & (t.hour >= h0) & (t.hour < h1)
        if r.sum() == 0:
            continue
        days[d] = dict(t=t[r], P=M[r][:, cols], B=busy[r][:, cols], N=N[r, 0], f=f[cols], bk=bk)

if not days:
    raise SystemExit("no sweeps in the chosen days and hours")

# ---- text summary
rows = []
print(f"{a.node}  {a.band}  {a.fmin}-{a.fmax} MHz  {h0:02d}:00-{h1:02d}:00 UK  margin {a.margin} dB")
for d, x in sorted(days.items()):
    fco = 100 * x["B"].mean(0)
    for j in np.flatnonzero(fco >= a.min_fco):
        b = x["B"][:, j].astype(int)
        edges = np.diff(np.r_[0, b, 0]); starts = np.flatnonzero(edges == 1); ends = np.flatnonzero(edges == -1)
        runs = ends - starts                                  # in sweeps
        dt = float(np.median(x["t"].to_series().diff().dt.total_seconds().dropna())) if len(x["t"]) > 1 else np.nan
        p_busy = x["P"][b == 1, j]; snr = p_busy - x["N"][b == 1]
        rows.append(dict(day=d, f_mhz=round(float(x["f"][j]), 4), fco_pct=round(float(fco[j]), 2),
                         n_runs=len(runs), median_run_s=round(float(np.median(runs) * dt), 1),
                         max_run_s=round(float(runs.max() * dt), 1),
                         first_busy=x["t"][b == 1][0].strftime("%H:%M:%S"), last_busy=x["t"][b == 1][-1].strftime("%H:%M:%S"),
                         median_dbm=round(float(np.median(p_busy)), 1), median_above_noise_db=round(float(np.median(snr)), 1),
                         sweeps=len(b), median_sweep_interval_s=round(float(dt), 2)))
S = pd.DataFrame(rows)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 20)
print(S.to_string(index=False) if len(S) else f"no bin reaches {a.min_fco} % busy in this window on these days")
S.to_csv(os.path.join(a.out, "spectrogram_summary.csv"), index=False)

# ---- figures: one row per day, power (left) and busy map (right)
D = sorted(days)
for chunk in [D[i:i + 6] for i in range(0, len(D), 6)]:
    fig, axs = plt.subplots(len(chunk), 2, figsize=(11, 2.0 * len(chunk)), dpi=150, squeeze=False)
    for k, d in enumerate(chunk):
        x = days[d]; tt = (x["t"].hour + x["t"].minute / 60 + x["t"].second / 3600).values
        ext = [x["f"][0], x["f"][-1], tt[-1], tt[0]]
        im = axs[k, 0].imshow(x["P"], aspect="auto", extent=ext, cmap="viridis",
                              vmin=np.nanpercentile(x["P"], 5), vmax=np.nanmax(x["P"]), interpolation="nearest")
        axs[k, 1].imshow(x["B"], aspect="auto", extent=ext, cmap="Greys", vmin=0, vmax=1, interpolation="nearest")
        fig.colorbar(im, ax=axs[k, 0], label="dBm", pad=0.01)
        for j in (0, 1):
            axs[k, j].axvline(122.48, color="r", lw=0.6, ls=":")
            axs[k, j].set_ylabel(f"{d}\nhour (UK)", fontsize=7)
        if k == 0:
            axs[k, 0].set_title("received power", fontsize=9); axs[k, 1].set_title(f"busy (> noise + {a.margin:g} dB)", fontsize=9)
    for j in (0, 1):
        axs[-1, j].set_xlabel("frequency (MHz); red dotted = 122.48 MHz")
    fig.suptitle(f"{a.node}, {a.fmin}-{a.fmax} MHz, {h0:02d}:00-{h1:02d}:00 UK, bins {days[chunk[0]]['bk']:.2f} kHz", fontsize=10)
    fig.tight_layout()
    fn = os.path.join(a.out, f"spectrogram_{chunk[0]}_{chunk[-1]}.png"); fig.savefig(fn); plt.close(fig)
    print("saved", fn)
print("saved", os.path.join(a.out, "spectrogram_summary.csv"))
