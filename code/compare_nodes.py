#!/usr/bin/env python3
"""
Compare every node (all Bristol nodes + Belfast) band by band:
occupancy, active bins, noise floor, and licensed vs active bins (Ofcom WTR).

Reads
  <results>/duty_per_bin_thr10dB_daily.csv   (from analyse_band.py)
  wtr_check/wtr_near_nodes.csv               (from check_wtr.py, run after updating it)
Writes
  <results>/node_band_summary.csv
  <results>/uhf_subband_summary.csv           (if the UHF band is present)
  <results>/fig_nodes_<band>.png

Run:
  python compare_nodes.py --results results_taxi_all
  python compare_nodes.py --results results_uhf
"""
import argparse, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ACTIVE = 1.0          # % occupancy for an "active" bin
BIN_MHZ = 0.12207     # common 122 kHz grid
FM_EDGE = 87.25       # Bristol VHF Low base bins above this are FM leakage
WTR_BAND = {"vhf_high_base": "VHF High base", "vhf_high_mob": "VHF High mobile",
            "vhf_low_base": "VHF Low base", "vhf_low_mob": "VHF Low mobile",
            "pmr446": "PMR446", "uhf_pmr": "UHF 425-470"}
UHF_SUB = [("425-430 Business Radio", 425.0, 430.0), ("430-440 amateur (433 ISM inside)", 430.0, 440.0),
           ("440-446 Business Radio", 440.0, 446.0), ("446.0-446.2 PMR446", 446.0, 446.2),
           ("446.2-450 Business Radio", 446.2, 450.0), ("450-470 Business Radio", 450.0, 470.0)]
EXEMPT = [(430.0, 440.0), (446.0, 446.2)]   # not Business Radio: left out of licence counts
COL = {"Belfast CSB": "#cc4125", "Bristol M Shed": "#0b5394", "Bristol BDFI": "#6fa8dc",
       "Bristol HH Wills": "#1d9e75", "Bristol Sloane Robinson": "#8e7cc3"}

ap = argparse.ArgumentParser()
ap.add_argument("--results", required=True)
ap.add_argument("--wtr", default="wtr_check/wtr_near_nodes.csv")
ap.add_argument("--duty", default="duty_per_bin_itu80_sweep_thr5dB_daily.csv",
                help="duty-per-bin file inside --results (from analyse_band.py)")
a = ap.parse_args()

d = pd.read_csv(os.path.join(a.results, a.duty))
tag = a.duty.replace("duty_per_bin_", "").replace(".csv", "")
d = d[~((d.band == "vhf_low_base") & (d.freq_mhz >= FM_EDGE))]
w = pd.read_csv(a.wtr) if os.path.exists(a.wtr) else None
lic_col = [c for c in w.columns if "licen" in c.lower()][0] if w is not None else None
if w is None:
    print(f"[warn] {a.wtr} not found: licence columns will be empty (run check_wtr.py first)")

rows = []
for b, gb in d.groupby("band"):
    for n, s in gb.groupby("node"):
        s = s.sort_values("freq_mhz")
        bins, duty = s.freq_mhz.values, s.duty_pct.values
        r = dict(band=b, node=n, bins=len(s), occupancy_pct=round(duty.mean(), 3),
                 active_bins=int((duty > ACTIVE).sum()), max_bin_pct=round(duty.max(), 2),
                 median_floor_dBm=round(s.floor_dBm.median(), 1) if "floor_dBm" in s else np.nan)
        if w is not None:
            wn = w[(w.node == n) & (w.band == WTR_BAND.get(b, ""))]
            for lo, hi in EXEMPT:
                wn = wn[~((wn.f_mhz >= lo) & (wn.f_mhz < hi))]
            idx = sorted({int(np.argmin(np.abs(bins - f))) for f in wn.f_mhz.unique()
                          if np.min(np.abs(bins - f)) <= BIN_MHZ})
            r.update(licences=wn[lic_col].nunique(), assignments=len(wn), licensed_bins=len(idx),
                     licensed_bins_active=int((duty[idx] > ACTIVE).sum()) if idx else 0,
                     median_licence_km=round(wn.dist_km.median(), 1) if len(wn) else np.nan)
        rows.append(r)
out = pd.DataFrame(rows)
out.to_csv(os.path.join(a.results, f"node_band_summary_{tag}.csv"), index=False)
for col in ["occupancy_pct", "active_bins", "median_floor_dBm", "licences", "licensed_bins", "licensed_bins_active"]:
    if col in out:
        print(f"\n{col}:")
        print(out.pivot(index="band", columns="node", values=col).to_string())

if "uhf_pmr" in d.band.values:
    u = d[d.band == "uhf_pmr"]
    sub = [dict(subband=nm, node=n, occupancy_pct=round(g[(g.freq_mhz >= lo) & (g.freq_mhz < hi)].duty_pct.mean(), 3),
                active_bins=int((g[(g.freq_mhz >= lo) & (g.freq_mhz < hi)].duty_pct > ACTIVE).sum()))
           for nm, lo, hi in UHF_SUB for n, g in u.groupby("node")]
    sub = pd.DataFrame(sub)
    sub.to_csv(os.path.join(a.results, f"uhf_subband_summary_{tag}.csv"), index=False)
    print("\nUHF occupancy by sub-range (%):")
    print(sub.pivot(index="subband", columns="node", values="occupancy_pct").to_string())
    print("\nUHF active bins by sub-range:")
    print(sub.pivot(index="subband", columns="node", values="active_bins").to_string())

for b, gb in d.groupby("band"):
    fig, ax = plt.subplots(figsize=(12, 4))
    for n, s in gb.groupby("node"):
        s = s.sort_values("freq_mhz")
        ax.step(s.freq_mhz, s.duty_pct, where="mid", lw=1.2, color=COL.get(n), label=n)
    if b == "uhf_pmr":
        for lo, hi in EXEMPT:
            ax.axvspan(lo, hi, color="#999999", alpha=0.12, lw=0)
    ax.axhline(ACTIVE, color="#888888", lw=0.8, ls=":")
    ax.set_xlabel("Frequency (MHz)"); ax.set_ylabel("Occupancy (% of sweeps)")
    ax.set_title(f"{WTR_BAND.get(b, b)}: all nodes, daily noise floor + 10 dB")
    ax.legend(frameon=False, fontsize=9); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(os.path.join(a.results, f"fig_nodes_{b}_{tag}.png"), dpi=200); plt.close(fig)
print(f"\nSaved {a.results}/node_band_summary_{tag}.csv and fig_nodes_<band>_{tag}.png")
