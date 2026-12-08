#!/usr/bin/env python3
"""
Overlap check between nodes (asked in the 1 Dec meeting):
  do the Bristol nodes record at the same times, and do they see the same signals?

Uses only existing results (method A, ITU-R SM.2256 80 % method); nothing is recomputed
from the sweeps:
  --timeline  fiesta_timeline_15min.csv  (fiesta_compare.py: per node, band, 15 min:
                                          band occupancy FBO and number of sweeps)
  --duty      duty_per_bin_itu80_sweep_thr5dB_daily.csv  (analyse_band.py: FCO per bin)
Belfast is included as a reference: Belfast vs Bristol shows how similar two
unrelated sites look, so Bristol-Bristol values can be judged against it.

Outputs (in --out):
  recording_overlap.csv   per node pair: % of 15-min slots recorded by both / one only / neither,
                          and how much a combined Bristol set would cover
  activity_correlation.csv per band and node pair: correlation of 15-min FBO over slots both
                          recorded (>= --min-sweeps sweeps each), and of the hour-of-day profile
  bin_similarity.csv      per taxi band and node pair: correlation of per-bin FCO, and how many
                          active bins (FCO >= 1 %) are shared (Jaccard index)
  fig_overlap.png         the three tables as heatmaps

  python code/overlap_check.py --timeline results/fiesta/fiesta_timeline_15min.csv \
      --duty results/vhf_ours/duty_per_bin_itu80_sweep_thr5dB_daily.csv --out results/overlap
"""
import argparse, itertools, os
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--timeline", required=True)
ap.add_argument("--duty", required=True)
ap.add_argument("--out", default="results/overlap")
ap.add_argument("--min-sweeps", type=int, default=100, help="sweeps a 15-min slot needs to count as recorded")
ap.add_argument("--active", type=float, default=1.0)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

ORDER = ["Belfast CSB", "Bristol BDFI", "Bristol HH Wills", "Bristol M Shed"]
FLAGGED = {("Bristol M Shed", b) for b in ["vhf_high_base", "vhf_high_mob", "vhf_low_base", "vhf_low_mob"]} | \
          {("Bristol BDFI", "vhf_low_mob"), ("Bristol HH Wills", "vhf_low_mob")}
pd.set_option("display.width", 200)

T = pd.read_csv(a.timeline, parse_dates=["t"])
nodes = [n for n in ORDER if n in set(T.node)]
pairs = list(itertools.combinations(nodes, 2))

# ---- 1. recording overlap (all bands come from the same sweep, so use one band) ----
ref = "airband" if "airband" in set(T.band) else T.band.iloc[0]
R = T[T.band == ref].pivot_table(index="t", columns="node", values="sweeps", aggfunc="sum").reindex(columns=nodes)
rec = R.fillna(0) >= a.min_sweeps
rows = []
for x, y in pairs:
    both, ox, oy = (rec[x] & rec[y]).mean(), (rec[x] & ~rec[y]).mean(), (~rec[x] & rec[y]).mean()
    rows.append(dict(node_a=x, node_b=y, slots=len(rec), both_pct=round(100 * both, 1),
                     only_a_pct=round(100 * ox, 1), only_b_pct=round(100 * oy, 1),
                     neither_pct=round(100 * (1 - both - ox - oy), 1),
                     a_alone_pct=round(100 * rec[x].mean(), 1), combined_pct=round(100 * (rec[x] | rec[y]).mean(), 1)))
brs = [n for n in nodes if n.startswith("Bristol")]
if brs:
    rows.append(dict(node_a="all Bristol nodes", node_b="", slots=len(rec), both_pct=round(100 * rec[brs].all(axis=1).mean(), 1),
                     combined_pct=round(100 * rec[brs].any(axis=1).mean(), 1)))
RO = pd.DataFrame(rows)
RO.to_csv(os.path.join(a.out, "recording_overlap.csv"), index=False)
print(f"1. RECORDING OVERLAP ({ref} timeline, 15-min slots, recorded = >= {a.min_sweeps} sweeps)")
print(RO.to_string(index=False))

# ---- 2. activity correlation per band ----
rows = []
for b, g in T.groupby("band"):
    F = g.pivot_table(index="t", columns="node", values="fbo_pct").reindex(columns=nodes)
    S = g.pivot_table(index="t", columns="node", values="sweeps").reindex(columns=nodes).fillna(0)
    for x, y in pairs:
        ok = (S[x] >= a.min_sweeps) & (S[y] >= a.min_sweeps) & F[x].notna() & F[y].notna()
        r = dict(band=b, node_a=x, node_b=y, common_slots=int(ok.sum()),
                 flagged=((x, b) in FLAGGED) or ((y, b) in FLAGGED))
        if ok.sum() >= 20:
            fx, fy = F.loc[ok, x], F.loc[ok, y]
            r.update(pearson_r=round(fx.corr(fy), 2), spearman_r=round(fx.corr(fy, method="spearman"), 2),
                     mean_a_pct=round(fx.mean(), 2), mean_b_pct=round(fy.mean(), 2))
            h = pd.DataFrame({"x": fx, "y": fy, "h": fx.index.tz_convert("Europe/London").hour if fx.index.tz else fx.index.hour}).groupby("h").mean()
            if len(h) >= 12:
                r["hour_profile_r"] = round(h.x.corr(h.y), 2)
        rows.append(r)
AC = pd.DataFrame(rows)
AC.to_csv(os.path.join(a.out, "activity_correlation.csv"), index=False)
print("\n2. ACTIVITY CORRELATION (15-min band occupancy, slots both nodes recorded)")
print(AC.to_string(index=False))

# ---- 3. per-bin similarity (taxi bands) ----
D = pd.read_csv(a.duty)
rows = []
for b, g in D.groupby("band"):
    P = g.pivot_table(index="freq_mhz", columns="node", values="duty_pct").reindex(columns=nodes)
    for x, y in pairs:
        ok = P[x].notna() & P[y].notna()
        if ok.sum() < 5:
            continue
        ax_, ay_ = P.loc[ok, x] >= a.active, P.loc[ok, y] >= a.active
        un = int((ax_ | ay_).sum())
        rows.append(dict(band=b, node_a=x, node_b=y, bins=int(ok.sum()),
                         fco_pearson_r=round(P.loc[ok, x].corr(P.loc[ok, y]), 2),
                         active_a=int(ax_.sum()), active_b=int(ay_.sum()), active_both=int((ax_ & ay_).sum()),
                         jaccard=round((ax_ & ay_).sum() / un, 2) if un else np.nan,
                         flagged=((x, b) in FLAGGED) or ((y, b) in FLAGGED)))
BS = pd.DataFrame(rows)
BS.to_csv(os.path.join(a.out, "bin_similarity.csv"), index=False)
print("\n3. PER-BIN SIMILARITY (FCO per bin over the whole period; active = FCO >= %.0f %%)" % a.active)
print(BS.to_string(index=False))

# ---- figure ----
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    lab = lambda r: f"{r.node_a.replace('Bristol ', '').replace('Belfast CSB', 'Belfast')}–{r.node_b.replace('Bristol ', '').replace('Belfast CSB', 'Belfast')}"
    fig, axs = plt.subplots(1, 3, figsize=(17, 5.5), gridspec_kw=dict(width_ratios=[1, 2.2, 1.6]))
    ro = RO[RO.node_b != ""].copy(); ro["pair"] = ro.apply(lab, axis=1)
    ro.set_index("pair")[["both_pct", "only_a_pct", "only_b_pct", "neither_pct"]].plot.barh(stacked=True, ax=axs[0], width=.7,
        color=["#0B5394", "#8FB8E8", "#C9D9EE", "#D9D5CC"], legend=True)
    axs[0].set_xlabel("% of 15-min slots"); axs[0].set_title("Recorded at the same time?"); axs[0].legend(fontsize=7)
    for ax, df, val, title in [(axs[1], AC, "pearson_r", "Band occupancy over time: correlation"),
                               (axs[2], BS, "fco_pearson_r", "Per-bin occupancy: correlation")]:
        if df.empty or val not in df:
            continue
        d = df.copy(); d["pair"] = d.apply(lab, axis=1)
        M = d.pivot_table(index="band", columns="pair", values=val)
        im = ax.imshow(M.values, vmin=-1, vmax=1, cmap="RdBu_r", aspect="auto")
        ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, rotation=45, ha="right", fontsize=8)
        ax.set_yticks(range(M.shape[0])); ax.set_yticklabels(M.index, fontsize=8); ax.set_title(title)
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                if np.isfinite(M.values[i, j]):
                    ax.text(j, i, f"{M.values[i, j]:.2f}", ha="center", va="center", fontsize=7)
        fig.colorbar(im, ax=ax, fraction=.04)
    fig.suptitle("Node overlap check (method A, 5 dB). Belfast pairs are the unrelated-site reference", fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "fig_overlap.png"), dpi=140)
except Exception as e:
    print("plot skipped:", e)
print(f"\nSaved {a.out}/recording_overlap.csv, activity_correlation.csv, bin_similarity.csv, fig_overlap.png")
