#!/usr/bin/env python3
"""
Licences vs observed use, counted per LICENCE (not per bin).

For each city and band:
  * licences in WTR  = distinct Ofcom licence numbers with a transmit (T) frequency in the band,
                       within 25 km of the node (same WTR list as licence_vs_use.py)
  * detected         = licences with at least one licensed frequency in a bin whose best FCO
                       over the city's nodes is >= 1 % (same rule as licence_vs_use.py)
  * used > 1 h/day   = the same with FCO >= 4.17 %
Caveat: one 122 kHz bin spans ~10 channels, so a licence is "detected" if ANY transmitter in its
bin is active; the script also reports how many licences share a bin with another licence.

  python code/licence_count.py --duty results/vhf_ours/duty_per_bin_itu80_sweep_thr5dB_daily.csv \
      --wtr <path to wtr_near_nodes.csv> --out results/licences
"""
import argparse, os
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--duty", required=True)
ap.add_argument("--wtr", required=True)
ap.add_argument("--out", default="results/licences")
ap.add_argument("--active", type=float, default=1.0)
ap.add_argument("--hour", type=float, default=100 / 24)
ap.add_argument("--exclude", nargs="*", default=["Bristol M Shed"])
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

BAND = {"vhf_high_base": "VHF High base", "vhf_high_mob": "VHF High mobile", "vhf_low_base": "VHF Low base",
        "vhf_low_mob": "VHF Low mobile", "uhf_pmr": "UHF 425-470"}
LIC_NODE = {"Belfast CSB": "Belfast CSB", "Bristol M Shed": "Bristol M Shed",
            "Bristol BDFI": "Bristol M Shed", "Bristol HH Wills": "Bristol M Shed"}

d = pd.read_csv(a.duty)
d = d[d.band.isin(BAND) & ~d.node.isin(a.exclude)]
w = pd.read_csv(a.wtr)
w = w[w["Station Type"].astype(str).str.upper() == "T"]

rows = []
for city in ["Belfast", "Bristol"]:
    dc = d[d.node.str.startswith(city)]
    lic_node = LIC_NODE[dc.node.iloc[0]] if len(dc) else None
    for b, name in BAND.items():
        g = dc[dc.band == b]
        if g.empty:
            continue
        # best FCO per bin over the city's nodes (same grid at all nodes)
        best = g.groupby("freq_mhz").duty_pct.max().sort_index()
        f = best.index.values
        step = float(np.median(np.diff(f)))
        lo, hi = f - step / 2, f + step / 2
        wl = w[(w.node == lic_node) & (w.band == name)][["Licence Number", "f_mhz"]].drop_duplicates()
        k = np.searchsorted(hi, wl.f_mhz.values, side="right")
        ok = (k < len(f)) & (wl.f_mhz.values >= lo[np.minimum(k, len(f) - 1)])
        wl = wl.assign(bin=np.where(ok, k, -1), fco=np.where(ok, best.values[np.minimum(k, len(f) - 1)], np.nan))
        wl_in = wl[wl.bin >= 0]
        per_lic = wl_in.groupby("Licence Number").fco.max()
        lic_per_bin = wl_in.groupby("bin")["Licence Number"].nunique()
        shared = wl_in[wl_in.bin.isin(lic_per_bin[lic_per_bin > 1].index)]["Licence Number"].nunique()
        rows.append(dict(city=city, band=name,
                         licences_in_wtr=int(wl["Licence Number"].nunique()),
                         licences_in_measured_band=int(len(per_lic)),
                         detected=int((per_lic >= a.active).sum()),
                         used_over_1h_day=int((per_lic >= a.hour).sum()),
                         detected_pct=round(100 * float((per_lic >= a.active).mean()), 1) if len(per_lic) else np.nan,
                         licences_sharing_a_bin=int(shared),
                         licensed_bins=int(wl_in.bin.nunique())))

R = pd.DataFrame(rows)
R.to_csv(os.path.join(a.out, "licence_count_per_licence.csv"), index=False)
print(R.to_string(index=False))
