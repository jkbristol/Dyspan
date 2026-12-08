#!/usr/bin/env python3
"""
Compare occupancy from our pipeline (analyse_band.py) with the Belfast code (run_belfast_code.py)
on the same cached data and the same margin.

Inputs
  <ours>/duty_per_bin_<method>_thr<M>dB_daily.csv          one or more methods
  <belfast>/<node>/<band>/code/stage3_duty_cycle/overall_per_bin_duty_cycle.csv
  <belfast>/<node>/<band>/code/stage3_duty_cycle/frequency_bin_mapping_assumed.csv
Outputs (in <ours>)
  method_comparison_thr<M>dB.csv   FBO, active bins, per-bin agreement for each node, band and method
  fig_methods_<band>_thr<M>dB.png  FCO per bin, all methods, one panel per node

  python compare_methods.py --ours results_itu --belfast runs_belfast --margin 5
"""
import argparse, glob, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ACTIVE_PCT = 1.0
ap = argparse.ArgumentParser()
ap.add_argument("--ours", required=True)
ap.add_argument("--belfast", required=True)
ap.add_argument("--margin", type=float, default=5.0)
a = ap.parse_args()

frames = []
for fn in glob.glob(os.path.join(a.ours, f"duty_per_bin_*_thr{a.margin:g}dB_daily.csv")):
    m = os.path.basename(fn)[len("duty_per_bin_"):].split(f"_thr{a.margin:g}dB")[0]
    d = pd.read_csv(fn)[["node", "band", "freq_mhz", "duty_pct"]]
    d["method"] = "ours_" + m
    frames.append(d)
for fn in glob.glob(os.path.join(a.belfast, "*", "*", "code", "stage3_duty_cycle", "overall_per_bin_duty_cycle.csv")):
    parts = fn.split(os.sep)
    node, band = parts[-5].replace("_", " "), parts[-4]
    mp = pd.read_csv(os.path.join(os.path.dirname(fn), "frequency_bin_mapping_assumed.csv"))
    d = pd.read_csv(fn).merge(mp, on="frequency_bin")
    frames.append(pd.DataFrame(dict(node=node, band=band, freq_mhz=d.assumed_centre_MHz.round(4),
                                    duty_pct=d.duty_cycle_percent, method="belfast_code")))
if not frames:
    raise SystemExit("No result files found: check --ours, --belfast and --margin.")
D = pd.concat(frames, ignore_index=True)
# pair bins by nearest frequency (within half a bin) to our grid, not by exact rounded value:
# Aditya's code rebuilds frequencies with linspace, so they can differ from ours by a few Hz
D["fkey"] = (D.freq_mhz * 1000).round().astype(int)
for (node, band), g in D.groupby(["node", "band"]):
    ours = g[g.method.str.startswith("ours")].freq_mhz.unique()
    if len(ours) == 0:
        continue
    ours = np.sort(ours); half = np.median(np.diff(ours)) / 2 if len(ours) > 1 else 0.05
    idx = g.index[~g.method.str.startswith("ours")]
    for i in idx:
        j = np.argmin(np.abs(ours - D.at[i, "freq_mhz"]))
        if abs(ours[j] - D.at[i, "freq_mhz"]) <= half:
            D.at[i, "fkey"] = int(round(ours[j] * 1000))

rows = []
for (node, band), g in D.groupby(["node", "band"]):
    P = g.pivot_table(index="fkey", columns="method", values="duty_pct")
    ref = "belfast_code" if "belfast_code" in P else None
    for m in P.columns:
        x = P[m].dropna()
        r = dict(node=node, band=band, method=m, bins=len(x), fbo_pct=round(x.mean(), 3),
                 active_bins=int((x > ACTIVE_PCT).sum()), median_bin_fco_pct=round(x.median(), 3))
        if ref and m != ref:
            j = P[[m, ref]].dropna()
            if len(j) > 2:
                r.update(vs_belfast_corr=round(float(np.corrcoef(j[m], j[ref])[0, 1]), 3),
                         vs_belfast_mean_abs_diff_pct=round(float((j[m] - j[ref]).abs().mean()), 3),
                         vs_belfast_max_abs_diff_pct=round(float((j[m] - j[ref]).abs().max()), 2),
                         active_in_both=int(((j[m] > ACTIVE_PCT) & (j[ref] > ACTIVE_PCT)).sum()))
        rows.append(r)
out = pd.DataFrame(rows).sort_values(["band", "node", "method"])
out.to_csv(os.path.join(a.ours, f"method_comparison_thr{a.margin:g}dB.csv"), index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 20)
print(out.to_string(index=False))

for band, g in D.groupby("band"):
    nodes = sorted(g.node.unique())
    fig, axs = plt.subplots(len(nodes), 1, figsize=(9, 2.3 * len(nodes)), dpi=200, squeeze=False, sharex=True)
    for ax, n in zip(axs[:, 0], nodes):
        for m, gg in g[g.node == n].groupby("method"):
            ax.plot(gg.freq_mhz, gg.duty_pct, lw=1, label=m)
        ax.set_title(n, fontsize=9); ax.set_ylabel("FCO (%)"); ax.grid(alpha=0.3)
    axs[0, 0].legend(fontsize=7)
    axs[-1, 0].set_xlabel("Frequency (MHz)")
    fig.suptitle(f"{band}: per-bin occupancy by method (margin {a.margin:g} dB)", fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(a.ours, f"fig_methods_{band}_thr{a.margin:g}dB.png")); plt.close(fig)
print(f"\nSaved {a.ours}/method_comparison_thr{a.margin:g}dB.csv and fig_methods_<band>_thr{a.margin:g}dB.png")
