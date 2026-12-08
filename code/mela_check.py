#!/usr/bin/env python3
"""
Belfast Mela (30 Aug 2026, 12:00-18:00) with OUR method, so the paper uses one method throughout:
ITU-R SM.2256 noise per sweep = linear mean of the quietest 20 % of the bins of the whole band,
busy if power > noise + margin (default 5 dB). Sub-bands (1950-1960 MHz, Wi-Fi channel 1) use the
noise of their whole band (2100 uplink 1920-1980 MHz, Wi-Fi 2400-2483.5 MHz), as for the Wi-Fi channels.
Only recorded sweeps count; nothing is filled in.

  python code/mela_check.py --cache cache_mela
"""
import argparse
import numpy as np
import pandas as pd
from analyse_band import load, noise_itu80_sweep, Q_STEP, Q_OFFSET, MISSING_CODE

SUB = {"cell_ul_2100": [("UL2100 1920-1980", 1920.0, 1980.0), ("UL2100 1950-1960", 1950.0, 1960.0)],
       "cell_ul_1800": [("UL1800 1710-1785", 1710.0, 1785.0)],
       "cell_ul_800": [("UL800 832-862", 832.0, 862.0)],
       "wifi24": [("WiFi band 2400-2483.5", 2400.0, 2483.5), ("WiFi ch1 2401-2423", 2401.0, 2423.0)]}

ap = argparse.ArgumentParser()
ap.add_argument("--cache", required=True)
ap.add_argument("--margin", type=float, default=5.0)
ap.add_argument("--event", default="2026-08-30")
ap.add_argument("--sundays", nargs="*", default=["2026-08-23", "2026-09-06"])
ap.add_argument("--win", nargs=2, type=int, default=[12, 18], help="local hours [start, end)")
ap.add_argument("--node", default="Belfast")
a = ap.parse_args()

rows = []
for node, bands in load(a.cache, list(SUB)).items():
    if a.node.lower() not in node.lower():
        continue
    for b, parts in bands.items():
        for t, q, f, bk in parts:
            M = np.where(q == MISSING_CODE, np.nan, q.astype(np.float32) * Q_STEP + Q_OFFSET)
            N = noise_itu80_sweep(M)                                   # whole band, per sweep
            valid = ~np.isnan(M); occ = (M > N + a.margin) & valid
            tl = pd.DatetimeIndex(t).tz_convert("Europe/London")
            for name, lo, hi in SUB[b]:
                m = (f >= lo) & (f <= hi)
                if not m.any():
                    continue
                nv = valid[:, m].sum(1)
                fbo = np.where(nv > 0, 100.0 * occ[:, m].sum(1) / np.maximum(nv, 1), np.nan)
                rows.append(pd.DataFrame({"sub": name, "day": tl.strftime("%Y-%m-%d"), "hour": tl.hour,
                                          "fbo": fbo, "busy": np.where(nv > 0, 100.0 * (fbo > 50), np.nan)}))
D = pd.concat(rows, ignore_index=True).dropna(subset=["fbo"]).reset_index(drop=True)
w0, w1 = a.win
inwin = (D.hour >= w0) & (D.hour < w1)
ev = D.day == a.event
groups = {"Mela day, event hours": ev & inwin,
          "Mela day, before (00-12)": ev & (D.hour < w0),
          "Mela day, after (18-24)": ev & (D.hour >= w1),
          "Other days, same hours": ~ev & inwin,
          "Other Sundays, same hours": D.day.isin(a.sundays) & inwin}

print(f"MELA CHECK  margin {a.margin:g} dB  event {a.event} {w0:02d}:00-{w1:02d}:00 local  other Sundays {a.sundays}")
print(f"days in data: {sorted(D.day.unique())}\n")
out = []
for s in sorted(D["sub"].unique()):
    for lab, msk in groups.items():
        x = D[(D["sub"] == s) & msk]
        out.append(dict(sub=s, group=lab, sweeps=len(x), fbo_pct=round(x.fbo.mean(), 3) if len(x) else np.nan,
                        channel_busy_pct=round(x.busy.mean(), 3) if len(x) and "ch1" in s else np.nan))
O = pd.DataFrame(out)
print(O.to_string(index=False))
evs = int(((D["sub"] == "UL2100 1920-1980") & ev & inwin).sum())
print(f"\nEvent window recorded: {evs} sweeps of ~{(w1 - w0) * 3600} at one sweep per second ({100 * evs / ((w1 - w0) * 3600):.0f} %)")

print("\nSame hours, every day (event-window mean per day, to show day-to-day variation):")
P = D[inwin].groupby(["sub", "day"]).agg(fbo=("fbo", "mean"), busy=("busy", "mean"), sweeps=("fbo", "size")).round(3)
print(P.to_string())

print("\nHourly on Mela day vs mean of other days (FBO %; channel-busy % for Wi-Fi ch1):")
for s in ["UL2100 1920-1980", "UL2100 1950-1960", "WiFi ch1 2401-2423"]:
    g = D[D["sub"] == s]
    col = "busy" if "ch1" in s else "fbo"
    h_ev = g[g.day == a.event].groupby("hour")[col].mean()
    h_ot = g[g.day != a.event].groupby("hour")[col].mean()
    print(f"HOUR {s.replace(' ', '_')} mela " + " ".join(f"({h},{v:.2f})" for h, v in h_ev.items()))
    print(f"HOUR {s.replace(' ', '_')} other " + " ".join(f"({h},{v:.2f})" for h, v in h_ot.items()))
