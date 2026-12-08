#!/usr/bin/env python3
"""
Licences vs observed use (taxi / Business Radio bands).

Compares the frequencies licensed near each node (Ofcom Wireless Telegraphy Register,
from check_wtr.py -> wtr_near_nodes.csv) with the measured frequency channel occupancy
(FCO, ITU-R SM.2256 §2.16) per bin, from analyse_band.py with method A (itu80_sweep).

Nothing is recomputed from the sweeps: occupancy comes unchanged from
duty_per_bin_itu80_sweep_thr5dB_daily.csv. This script only looks up, for each licensed
frequency, the bin that contains it.

Rules (stated in the output):
  * a bin "contains" a licence if the licensed centre frequency lies inside the bin
    (bin centre +- half the bin spacing). One 122 kHz bin holds up to ~10 x 12.5 kHz
    channels, so results are per bin, not per licence (ITU-R SM.2256 §3.1: a wide
    measurement bandwidth makes neighbouring channels look occupied).
  * use classes from the bin FCO (method A, 5 dB):
        not seen   FCO < 1 %                (same 1 % rule as "active bins")
        light      1 % <= FCO < 4.17 %      (busy up to 1 hour a day on average)
        used       FCO >= 4.17 %            (busy more than 1 hour a day)
  * transmit (T) rows only, unique frequencies per band.
  * Bristol nodes all use the licences within 25 km of M Shed (the WTR search was done
    for M Shed; BDFI and HH Wills are in the same city centre). Belfast uses its own.
  * results for node/band pairs flagged unreliable (method A > 2 x D and > 1 point)
    are marked, not removed.

  python code/licence_vs_use.py --duty results/vhf_ours/duty_per_bin_itu80_sweep_thr5dB_daily.csv \
      --wtr wtr_near_nodes.csv --out results/licences
"""
import argparse, os
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--duty", required=True, help="duty_per_bin_itu80_sweep_thr5dB_daily.csv (method A)")
ap.add_argument("--wtr", required=True, help="wtr_near_nodes.csv from check_wtr.py")
ap.add_argument("--out", default="results/licences")
ap.add_argument("--active", type=float, default=1.0, help="FCO %% above which a bin counts as seen in use")
ap.add_argument("--hour", type=float, default=100 / 24, help="FCO %% equal to 1 hour a day")
ap.add_argument("--exclude", nargs="*", default=["Bristol M Shed"], help="nodes left out of the city summary")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

BAND = {"vhf_high_base": "VHF High base", "vhf_high_mob": "VHF High mobile", "vhf_low_base": "VHF Low base",
        "vhf_low_mob": "VHF Low mobile", "uhf_pmr": "UHF 425-470"}
LIC_NODE = {"Belfast CSB": "Belfast CSB", "Bristol M Shed": "Bristol M Shed",
            "Bristol BDFI": "Bristol M Shed", "Bristol HH Wills": "Bristol M Shed"}
FLAGGED = {("Bristol M Shed", b) for b in ["vhf_high_base", "vhf_high_mob", "vhf_low_base", "vhf_low_mob"]} | \
          {("Bristol BDFI", "vhf_low_mob"), ("Bristol HH Wills", "vhf_low_mob")}

d = pd.read_csv(a.duty)
d = d[d.band.isin(BAND)]
w = pd.read_csv(a.wtr)
w = w[w["Station Type"].astype(str).str.upper() == "T"]
lic = w.groupby(["node", "band"]).f_mhz.apply(lambda s: np.unique(s.values)).to_dict()
lic_ids = w.groupby(["node", "band", "f_mhz"])["Licence Number"].nunique().to_dict()


def cls(v):
    if not np.isfinite(v):
        return "no data"
    return "not seen" if v < a.active else ("light" if v < a.hour else "used")


bins_out, summ = [], []
for (node, b), g in d.groupby(["node", "band"]):
    g = g.sort_values("freq_mhz").reset_index(drop=True)
    f = g.freq_mhz.values
    step = float(np.median(np.diff(f)))
    lo, hi = f - step / 2, f + step / 2
    ln = LIC_NODE.get(node)
    lf = lic.get((ln, BAND[b]), np.array([]))
    k = np.searchsorted(hi, lf, side="right")                  # bin index holding each licensed frequency
    inside = (k < len(f)) & (lf >= lo[np.minimum(k, len(f) - 1)])
    per_bin = {}
    for fr, kk in zip(lf[inside], k[inside]):
        per_bin.setdefault(int(kk), []).append(fr)
    g["licensed_freqs"] = [len(per_bin.get(i, [])) for i in range(len(f))]
    g["licences"] = [sum(lic_ids.get((ln, BAND[b], fr), 0) for fr in per_bin.get(i, [])) for i in range(len(f))]
    g["licensed_mhz"] = [";".join(f"{x:.4f}" for x in per_bin.get(i, [])) for i in range(len(f))]
    g["use_class"] = [cls(v) for v in g.duty_pct.values]
    g["flagged_unreliable"] = (node, b) in FLAGGED
    bins_out.append(g)
    L, U = g[g.licensed_freqs > 0], g[g.licensed_freqs == 0]
    summ.append(dict(
        node=node, band=BAND[b], licence_list=ln, flagged_unreliable=(node, b) in FLAGGED,
        licensed_freqs=int(len(lf)), licensed_freqs_outside_band=int((~inside).sum()),
        bins=len(g), licensed_bins=len(L),
        licensed_not_seen=int((L.use_class == "not seen").sum()),
        licensed_light=int((L.use_class == "light").sum()),
        licensed_used=int((L.use_class == "used").sum()),
        licensed_no_data=int((L.use_class == "no data").sum()),
        licensed_bins_seen_pct=round(100 * float((L.duty_pct >= a.active).mean()), 1) if len(L) else np.nan,
        licensed_median_fco_pct=round(float(L.duty_pct.median()), 3) if len(L) else np.nan,
        unlicensed_bins=len(U), unlicensed_seen=int((U.duty_pct >= a.active).sum()),
        unlicensed_seen_mhz=";".join(f"{x:.3f}" for x in U.freq_mhz[U.duty_pct >= a.active])))

bins = pd.concat(bins_out)
S = pd.DataFrame(summ)
bins.to_csv(os.path.join(a.out, "licence_per_bin.csv"), index=False)
S.to_csv(os.path.join(a.out, "licence_summary.csv"), index=False)
with open(os.path.join(a.out, "README.txt"), "w") as fh:
    fh.write(__doc__)

# ---- city summary: each licensed bin counted once per city ----
city_rows = []
cb = bins[(bins.licensed_freqs > 0) & ~bins.node.isin(a.exclude)].copy()
cb["city"] = cb.node.str.split().str[0]
for (city, b), g in cb.groupby(["city", "band"]):
    per = g.groupby("freq_mhz").agg(best=("duty_pct", "max"), nodes_seen=("duty_pct", lambda v: int((v >= a.active).sum())))
    city_rows.append(dict(city=city, band=BAND[b], nodes=";".join(sorted(g.node.unique())),
                          licensed_bins=len(per), in_use=int((per.best >= a.active).sum()),
                          used=int((per.best >= a.hour).sum()), light=int(((per.best >= a.active) & (per.best < a.hour)).sum()),
                          in_use_pct=round(100 * float((per.best >= a.active).mean()), 1),
                          seen_by_one_node=int((per.nodes_seen == 1).sum()), seen_by_2plus=int((per.nodes_seen >= 2).sum())))
C = pd.DataFrame(city_rows)
C.to_csv(os.path.join(a.out, "licence_city_summary.csv"), index=False)
pd.set_option("display.width", 220)
print(S.drop(columns=["unlicensed_seen_mhz", "licence_list"]).to_string(index=False))
print("\nCITY SUMMARY (each licensed bin once per city; left out: %s)" % ", ".join(a.exclude))
print(C.to_string(index=False))
print("\nActive bins with no licence inside them (FCO >= %.0f %%):" % a.active)
for r in S.itertuples():
    if r.unlicensed_seen:
        mh = r.unlicensed_seen_mhz.split(";")
        more = f" ... (+{len(mh) - 12} more, see licence_per_bin.csv)" if len(mh) > 12 else ""
        print(f"  {r.node:17s} {r.band:16s} {len(mh):3d} bins: {';'.join(mh[:12])}{more}{'  (flagged)' if r.flagged_unreliable else ''}")

try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    bands = [x for x in BAND.values() if x in set(S.band)]
    nodes = ["Belfast CSB", "Bristol M Shed", "Bristol BDFI", "Bristol HH Wills"]
    fig, axs = plt.subplots(1, len(bands), figsize=(3.2 * len(bands), 3.6), sharey=False)
    axs = np.atleast_1d(axs)
    cols = {"used": "#0B5394", "light": "#8FB8E8", "not seen": "#D9D5CC", "no data": "#ffffff"}
    for ax, bnd in zip(axs, bands):
        sub = S[S.band == bnd].set_index("node").reindex(nodes)
        x = np.arange(len(nodes)); bottom = np.zeros(len(nodes))
        for c, colname in [("used", "licensed_used"), ("light", "licensed_light"), ("not seen", "licensed_not_seen")]:
            v = sub[colname].fillna(0).values
            ax.bar(x, v, bottom=bottom, color=cols[c], edgecolor="#555", lw=.4, label=c); bottom += v
        for i, fl in enumerate(sub.flagged_unreliable.fillna(False).values):
            if fl:
                ax.text(i, bottom[i], "⚑", ha="center", va="bottom", color="#c0392b")
        ax.set_xticks(x); ax.set_xticklabels([n.replace("Bristol ", "") for n in nodes], rotation=30, ha="right", fontsize=8)
        ax.set_title(bnd, fontsize=9)
    axs[0].set_ylabel("licensed bins (122 kHz)")
    axs[-1].legend(fontsize=7, frameon=False)
    fig.suptitle("Licensed bins by measured use (method A, 5 dB): used > 1 h/day, light <= 1 h/day, not seen < 1 %", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "fig_licences.png"), dpi=150)
except Exception as e:  # plotting is optional
    print("plot skipped:", e)
print(f"\nSaved {a.out}/licence_summary.csv, licence_city_summary.csv, licence_per_bin.csv, fig_licences.png")
