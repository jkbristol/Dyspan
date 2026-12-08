#!/usr/bin/env python3
"""
Event-week figures from whole_spectrum.py output (no new processing of raw files).

  python code/plot_event_weeks.py --cache results/whole/cache --out results/whole

Weeks (local dates, inclusive):
  fiesta: 2026-08-04 .. 2026-08-10   event days 7-9 Aug (Bristol International Balloon Fiesta)
  mela:   2026-08-24 .. 2026-08-30   event day 30 Aug   (Belfast Mela, 12:00-18:00)

Outputs (per week):
  coverage_<week>.csv          hours with data per node (to choose the Bristol node)
  occupancy_<week>.csv         whole-sweep occupancy per node, per day and for the week
  heat_<week>_<node>.png       hour x 10 MHz occupancy map (grey = no data)
  cdf_<week>.png               CDF of received power, one line per node
  profile_<week>.png           whole-sweep occupancy by hour of day, one line per node
  event_blocks_<week>.csv      10 MHz blocks that change most on event days vs other days
Occupancy is always busy samples / measured samples, so gaps are not counted as idle.
"""
import argparse, glob, os
from datetime import date, timedelta
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

WEEKS = {"fiesta": ("2026-08-04", "2026-08-10", ["2026-08-07", "2026-08-08", "2026-08-09"]),
         "mela": ("2026-08-24", "2026-08-30", ["2026-08-30"])}
NODES = ["Belfast-Computer-Science-Building", "Bristol-M-Shed",
         "Bristol-Bristol-Digital-Futures-Institute", "Bristol-HH-Wills-Physics-Laboratory"]
SHORT = {"Belfast-Computer-Science-Building": "Belfast", "Bristol-M-Shed": "Bristol M Shed",
         "Bristol-Bristol-Digital-Futures-Institute": "Bristol BDFI",
         "Bristol-HH-Wills-Physics-Laboratory": "Bristol HH Wills"}
HIST_LO, HIST_STEP = -140.0, 0.5


def days(a, b):
    d, e = date.fromisoformat(a), date.fromisoformat(b)
    while d <= e:
        yield d
        d += timedelta(days=1)


def load_day(cache, node, d, margin):
    fn = os.path.join(cache, f"{node}_{d}_m{margin:g}.npz")
    return dict(np.load(fn)) if os.path.exists(fn) else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", default="results/whole/cache")
    ap.add_argument("--out", default="results/whole")
    ap.add_argument("--margin", type=float, default=5.0)
    ap.add_argument("--nodes", nargs="+", default=NODES)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    for wk, (d0, d1, ev) in WEEKS.items():
        dl = list(days(d0, d1))
        cov, occ_rows, cdf, prof, evrows = [], [], {}, {}, []
        for node in a.nodes:
            per = [load_day(a.cache, node, d, a.margin) for d in dl]
            ref = next((p for p in per if p is not None), None)
            if ref is None:
                cov.append(dict(node=SHORT[node], days_with_file=0, hours_with_data=0, hours_pct=0.0))
                continue
            nb = ref["busy"].shape[1]; fb = ref["f_blocks"]
            B = np.zeros((len(dl) * 24, nb)); V = np.zeros_like(B); H = np.zeros((nb, ref["hist"].shape[1]))
            for i, p in enumerate(per):
                if p is None:
                    continue
                B[i*24:(i+1)*24] = p["busy"]; V[i*24:(i+1)*24] = p["valid"]; H += p["hist"]
                db = p["busy"].sum(); dv = p["valid"].sum()
                occ_rows.append(dict(node=SHORT[node], day=str(dl[i]), event_day=str(dl[i]) in ev,
                                     hours_with_data=int((p["sweeps"] > 0).sum()),
                                     occupancy_pct=round(100 * db / dv, 3) if dv else np.nan))
            hrs = int((V.sum(1) > 0).sum())
            cov.append(dict(node=SHORT[node], days_with_file=sum(p is not None for p in per),
                            hours_with_data=hrs, hours_pct=round(100 * hrs / (24 * len(dl)), 1)))
            occ_rows.append(dict(node=SHORT[node], day="WEEK", event_day=False, hours_with_data=hrs,
                                 occupancy_pct=round(100 * B.sum() / V.sum(), 3) if V.sum() else np.nan))

            # heat map: hour x 10 MHz
            with np.errstate(invalid="ignore", divide="ignore"):
                O = np.where(V > 0, 100 * B / V, np.nan)
            fig, ax = plt.subplots(figsize=(7.2, 3.6))
            cmap = plt.get_cmap("viridis").copy(); cmap.set_bad("0.85")
            im = ax.imshow(np.ma.masked_invalid(np.clip(O.T, 0.01, 100)), aspect="auto", origin="lower",
                           cmap=cmap, norm=LogNorm(0.01, 100),
                           extent=[0, len(dl) * 24, fb[0] - 5, fb[-1] + 5], interpolation="nearest")
            ax.set_xticks(np.arange(len(dl)) * 24 + 12)
            ax.set_xticklabels([f"{d:%d %b}" for d in dl], fontsize=8)
            for d in ev:
                i = dl.index(date.fromisoformat(d))
                ax.axvspan(i * 24, (i + 1) * 24, fill=False, ec="red", lw=1.2)
            ax.set_ylabel("Frequency (MHz)"); ax.set_title(f"{SHORT[node]}: occupancy per hour and 10 MHz block "
                                                           f"(ITU, +{a.margin:g} dB); red = event day", fontsize=9)
            fig.colorbar(im, ax=ax, label="Occupancy (%)")
            fig.tight_layout(); fig.savefig(os.path.join(a.out, f"heat_{wk}_{SHORT[node].replace(' ', '_')}.png"), dpi=200)
            plt.close(fig)

            # CDF of received power (all bins, all sweeps of the week)
            h = H.sum(0)
            if h.sum():
                cdf[SHORT[node]] = (HIST_LO + HIST_STEP * (np.arange(len(h)) + 0.5), np.cumsum(h) / h.sum())
            # hour-of-day profile of whole-sweep occupancy
            Bh = B.reshape(len(dl), 24, nb).sum((0, 2)); Vh = V.reshape(len(dl), 24, nb).sum((0, 2))
            with np.errstate(invalid="ignore", divide="ignore"):
                prof[SHORT[node]] = np.where(Vh > 0, 100 * Bh / Vh, np.nan)

            # blocks that change most on event days vs other days of the week
            evi = [dl.index(date.fromisoformat(d)) for d in ev]
            m_ev = np.zeros(len(dl) * 24, bool)
            for i in evi:
                m_ev[i*24:(i+1)*24] = True
            Be, Ve = B[m_ev].sum(0), V[m_ev].sum(0); Bn, Vn = B[~m_ev].sum(0), V[~m_ev].sum(0)
            with np.errstate(invalid="ignore", divide="ignore"):
                oe, on = 100 * Be / Ve, 100 * Bn / Vn
            for k in range(nb):
                if Ve[k] and Vn[k]:
                    evrows.append(dict(node=SHORT[node], block_mhz=f"{fb[k]-5:.0f}-{fb[k]+5:.0f}",
                                       event_pct=round(oe[k], 3), other_pct=round(on[k], 3),
                                       change_pts=round(oe[k] - on[k], 3)))

        pd.DataFrame(cov).to_csv(os.path.join(a.out, f"coverage_{wk}.csv"), index=False)
        pd.DataFrame(occ_rows).to_csv(os.path.join(a.out, f"occupancy_{wk}.csv"), index=False)
        ev_df = pd.DataFrame(evrows)
        if len(ev_df):
            ev_df.sort_values("change_pts", ascending=False).groupby("node").head(10) \
                 .to_csv(os.path.join(a.out, f"event_blocks_{wk}.csv"), index=False)

        fig, ax = plt.subplots(figsize=(3.5, 2.6))
        for k, (x, y) in cdf.items():
            ax.plot(x, y, label=k, lw=1.2)
        ax.set_xlabel("Received power (dBm)"); ax.set_ylabel("CDF"); ax.set_xlim(-130, -30)
        ax.grid(alpha=0.3); ax.legend(fontsize=6); fig.tight_layout()
        fig.savefig(os.path.join(a.out, f"cdf_{wk}.png"), dpi=200); plt.close(fig)

        fig, ax = plt.subplots(figsize=(3.5, 2.6))
        for k, y in prof.items():
            ax.plot(range(24), y, marker=".", label=k, lw=1.2)
        ax.set_xlabel("Hour (UK local)"); ax.set_ylabel("Whole-sweep occupancy (%)")
        ax.grid(alpha=0.3); ax.legend(fontsize=6); fig.tight_layout()
        fig.savefig(os.path.join(a.out, f"profile_{wk}.png"), dpi=200); plt.close(fig)

        print(f"\n===== {wk.upper()} WEEK {d0} .. {d1} (event days {', '.join(ev)})")
        print(pd.DataFrame(cov).to_string(index=False))
        o = pd.DataFrame(occ_rows)
        if len(o):
            print(o.pivot_table(index="day", columns="node", values="occupancy_pct").to_string())
        if len(ev_df):
            print("\nTop blocks: event days vs other days (percentage points)")
            print(ev_df.sort_values("change_pts", ascending=False).groupby("node").head(5).to_string(index=False))
    print(f"\nSaved in {a.out}/")


if __name__ == "__main__":
    main()
