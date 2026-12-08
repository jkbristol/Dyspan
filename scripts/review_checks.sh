#!/bin/bash
# Reviewer checks: (1) Fiesta vs the next weekend, (2) bin-spacing change on 13 Aug, (3) Fiesta figure numbers
cd ~/dyspan_itu && source ~/dyspan/venv/bin/activate && mkdir -p logs results
C1=~/dyspan_itu/cache_airband_aug; C2=~/dyspan_itu/cache_fiesta_aug
echo "===== 1. CONTROL WEEKEND 14-16 Aug (real Fiesta days 7-9 Aug removed)"
python code/fiesta_compare.py --cache $C1 $C2 --event-days 2026-08-14 2026-08-15 2026-08-16 \
   --exclude-days 2026-08-07 2026-08-08 2026-08-09 --out results/fiesta_ctrl_weekend 2>&1 | tail -60
echo; echo "===== 2. BIN-SPACING CHANGE ON 13 AUG (daily FBO before vs after)"
python code/daily_fbo.py --cache ~/dyspan/cache_all --bands vhf_high_base uhf_pmr 2>&1 | tail -40
echo; echo "===== 3. FIESTA FIGURE: 122.48 MHz bin by time of day (mean of 15-min FCO, event vs normal days)"
python - <<'PY'
import glob, pandas as pd
f = sorted(glob.glob("results/fiesta/*timeline*.csv"))
print("timeline file:", f)
T = pd.read_csv(f[0]); T = T[T.band == "airband"].copy()
T["t"] = pd.to_datetime(T.t, utc=True).dt.tz_convert("Europe/London")
T["day"] = T.t.dt.strftime("%Y-%m-%d"); T["hh"] = T.t.dt.hour + T.t.dt.minute / 60
T["grp"] = T.day.isin(["2026-08-07", "2026-08-08", "2026-08-09"]).map({True: "fiesta", False: "normal"})
P = T.dropna(subset=["focus_fco_pct"]).groupby(["node", "grp", "hh"]).focus_fco_pct.mean().round(3)
for (n, g), s in P.groupby(level=[0, 1]):
    print(f"FIG {n.replace(' ','_')} {g} " + " ".join(f"({h:.2f},{v})" for (_, _, h), v in s.items()))
PY
