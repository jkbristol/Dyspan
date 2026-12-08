#!/usr/bin/env python3
"""
Band occupancy analysis for the taxi / Business Radio bands (input: cache from extract_band.py).
Method follows Report ITU-R SM.2256-2 and is aligned with the Belfast Wi-Fi pipeline (stages 1, 3-6).

Per node and band:
  * noise reference (--method):
      itu80_sweep (default) = ITU "80 % method" per sweep, across the band's bins,
                              exactly as in the Belfast code (no bins excluded)
      itu80_time            = per bin: lowest 20 % of that bin's samples over the day
                              (approximates the ITU "free time slots" method, SM.2256 §3.4.2)
      itu80_shape           = Aditya's per-sweep noise level + a smooth per-frequency offset
                              N(t,f) = A(t) + S(f): S(f) = each bin's quiet level relative to A(t)
                              (lowest 20 % over the day), smoothed with a running median over
                              SHAPE_MHZ so it follows a sloping floor but not narrow carriers
      itu80_hour            = as itu80_time, re-estimated for each clock hour; hours with fewer than
                              MIN_HOUR_SWEEPS sweeps use that day's per-bin estimate (reported)
      p10                   = 10th percentile per bin per day (earlier runs)
    "80 % method" = discard the highest 80 % of samples, linear (mW) mean of the lowest 20 %
  * occupied           = power > noise + THRESH dB
  * FCO per bin        = % of valid sweeps occupied (recording gaps are not counted as idle)
  * active bins        = bins with FCO > ACTIVE_PCT
  * FBO                = mean FCO over all bins of the band
  * busy hour          = local hour with the highest mean FBO
  * margin sweep       = FBO and FCO for each margin in --margins (sensitivity, Belfast stage 6)
  * gaps               = intervals > GAP_FACTOR x median interval, per node and day (Belfast stage 1)
  * busy/idle runs     = consecutive occupied / free sweeps per active bin, split at gaps (Belfast stage 5)

  python analyse_band.py --cache cache_all --method itu80_sweep --thresh 5 --out results_itu
"""
import argparse, glob, os, warnings
warnings.filterwarnings("ignore", message="All-NaN slice encountered")   # expected for bins with no data on a day
from collections import defaultdict
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Q_OFFSET, Q_STEP = -140.0, 0.5
ACTIVE_PCT = 1.0
NOISE_FRACTION = 0.20
LOW_DB = 6.0         # diagnostic only: count bins whose daily median is > LOW_DB below the band's median
MISSING_CODE = 0     # cache code for "no measurement in this bin" (regrid placeholder); read as missing (NaN)
GAP_FACTOR = 2.0
MIN_HOUR_SWEEPS = 300
SHAPE_MHZ = 3.0         # itu80_shape: running-median window across frequency   # itu80_hour: below this, the hour falls back to the day's per-bin noise
SHORT = {"Bristol-M-Shed": "Bristol M Shed",
         "Bristol-Bristol-Digital-Futures-Institute": "Bristol BDFI",
         "Bristol-HH-Wills-Physics-Laboratory": "Bristol HH Wills",
         "Bristol-Sloane-Robinson-Building": "Bristol Sloane Robinson",
         "Belfast-Computer-Science-Building": "Belfast CSB"}
DAYS = ["Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"]


def load(cache, only=None):
    """data[node][band] = list of (times, power_uint8[n_sweeps, n_bins], freqs, bin_khz)"""
    data = defaultdict(lambda: defaultdict(list))
    for fn in sorted(glob.glob(os.path.join(cache, "*.npz"))):
        z = np.load(fn, allow_pickle=True)
        node = str(z["node"]); t = pd.to_datetime(z["t"], utc=True)
        for k in z.files:
            if k.endswith("__q"):
                b = k[:-3]
                if only and b not in only:
                    continue
                data[node][b].append((t, z[k], z[b + "__f"], float(z["bin_khz"])))
    return data


def lin_mean_db(x, axis):
    return 10.0 * np.log10(np.nanmean(10.0 ** (x / 10.0), axis=axis))


def noise_itu80_time(M):
    """Per bin: linear mean of the lowest 20 % of that bin's samples over the day."""
    p = np.nanpercentile(M, 100 * NOISE_FRACTION, axis=0)
    return lin_mean_db(np.where(M <= p, M, np.nan), axis=0)[None, :]          # (1, K)


def noise_itu80_hour(M, t):
    """Per bin, per clock hour: lowest 20 % of that bin's samples in the hour.
    Returns (n, K) noise and the number of sweeps whose hour used the day fallback."""
    N = np.empty_like(M)
    day = noise_itu80_time(M)[0]
    hours = t.floor("h").values
    fallback = 0
    for h in np.unique(hours):
        idx = np.flatnonzero(hours == h)
        if len(idx) >= MIN_HOUR_SWEEPS:
            N[idx] = noise_itu80_time(M[idx])[0]
        else:
            N[idx] = day; fallback += len(idx)
    # a bin with no samples in an hour keeps the day value
    bad = np.isnan(N); N[bad] = np.broadcast_to(day, N.shape)[bad]
    return N, fallback


def noise_itu80_shape(M, freqs):
    """Aditya's per-sweep level A(t) plus a smooth per-frequency offset S(f)."""
    A = noise_itu80_sweep(M)                               # (n, 1)
    R = M - A                                              # each bin relative to the band's quiet level
    S_raw = noise_itu80_time(R)[0]                         # bin's own quiet level, relative (K,)
    step = np.median(np.diff(freqs)) if len(freqs) > 1 else 0.122
    half = max(1, int(round(SHAPE_MHZ / step / 2)))
    S = np.array([np.nanmedian(S_raw[max(0, k - half):k + half + 1]) for k in range(len(S_raw))])
    S = np.where(np.isnan(S), 0.0, S)
    return A + S[None, :], S


def noise_itu80_sweep(M):
    """Per sweep: linear mean of the lowest 20 % of the measured bins (Belfast method, no exclusion).
    Bins without a measurement (NaN) are not counted, as in any per-sweep average."""
    nvalid = (~np.isnan(M)).sum(axis=1)
    keep = np.maximum(1, (NOISE_FRACTION * nvalid).astype(int))
    S = np.sort(M, axis=1)                                 # NaNs sort last
    mask = np.arange(M.shape[1])[None, :] < keep[:, None]
    return lin_mean_db(np.where(mask, S, np.nan), axis=1)[:, None]               # (n, 1)


def low_bins(M):
    """Diagnostic only (nothing is excluded): bins far below the rest of the band, e.g. filter edges."""
    med = np.nanmedian(M, axis=0)
    return int((med < np.nanmedian(med) - LOW_DB).sum())   # all-missing bins give NaN here and are not counted


def runs_1d(x, brk):
    """Lengths (in sweeps) of busy and idle runs of boolean x; brk[i]=True starts a new segment at i."""
    busy, idle = [], []
    seg = np.flatnonzero(brk)
    for s, e in zip(np.r_[0, seg], np.r_[seg, len(x)]):
        y = x[s:e]
        if len(y) == 0:
            continue
        ch = np.flatnonzero(np.diff(y.astype(np.int8))) + 1
        st = np.r_[0, ch]; ln = np.diff(np.r_[st, len(y)])
        for a, l in zip(st, ln):
            (busy if y[a] else idle).append(l)
    return busy, idle


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    ap.add_argument("--thresh", type=float, default=5.0, help="main margin above the noise reference (dB)")
    ap.add_argument("--margins", type=float, nargs="+", default=[3, 4, 5, 6, 7, 8, 10],
                    help="margins for the sensitivity sweep (dB)")
    ap.add_argument("--method", choices=["itu80_sweep", "itu80_shape", "itu80_time", "itu80_hour", "p10"], default="itu80_sweep")
    ap.add_argument("--out", default="results_itu")
    ap.add_argument("--bands", nargs="+", default=None, help="only these bands (default: all in the cache)")
    ap.add_argument("--noise-fraction", type=float, default=0.20,
                    help="share of quietest bins used as the noise reference (ITU 80 %% method: 0.20)")
    a = ap.parse_args()
    global NOISE_FRACTION
    NOISE_FRACTION = a.noise_fraction
    margins = sorted(set(a.margins) | {a.thresh})
    os.makedirs(a.out, exist_ok=True)
    tag = f"{a.method}_thr{a.thresh:g}dB_daily"
    data = load(a.cache, a.bands)

    summary, duty_rows, sens_rows, gap_rows, run_rows = [], [], [], [], []
    heat = {}
    for node, bands in data.items():
        for b, parts in bands.items():
            bk = pd.Series([p[3] for p in parts]).round(1)
            keep = [p for p, k in zip(parts, bk) if k == bk.mode()[0]]
            keys = sorted({int(round(f * 1000)) for p in keep for f in p[2]})
            col = {k: i for i, k in enumerate(keys)}
            freqs = np.array(keys) / 1000.0
            K = len(keys)
            occ_m = {m: np.zeros(K, np.int64) for m in margins}
            valid_n = np.zeros(K, np.int64)
            floors, band_occ, tt, dead_bins, missing = [], [], [], [], []
            fallback_n = 0
            shapes = []
            busy_runs = defaultdict(list); idle_runs = defaultdict(list)
            occ_store, brk_store, dt_store = [], [], []
            for p in keep:
                M = np.full((p[1].shape[0], K), np.nan, dtype=np.float32)
                idx = [col[int(round(f * 1000))] for f in p[2]]
                q = p[1]
                M[:, idx] = np.where(q == MISSING_CODE, np.nan, q.astype(np.float32) * Q_STEP + Q_OFFSET)
                missing.append(float((q == MISSING_CODE).mean()))
                t = pd.DatetimeIndex(p[0]).tz_convert("UTC") if p[0].tz is not None else pd.DatetimeIndex(p[0]).tz_localize("UTC")
                order = np.argsort(t.values); t = t[order]; M = M[order]
                # --- gaps (Belfast stage 1) ---
                dt = np.diff(t.values).astype("timedelta64[ms]").astype(float) / 1000.0
                med_dt = float(np.median(dt[dt > 0])) if (dt > 0).any() else np.nan
                gap = dt > GAP_FACTOR * med_dt
                span_h = (t[-1] - t[0]).total_seconds() / 3600 if len(t) > 1 else 0
                gap_rows.append(dict(node=SHORT.get(node, node), band=b, date=str(t[0].date()), sweeps=len(t),
                                     median_interval_s=round(med_dt, 3), max_interval_s=round(float(dt.max()) if len(dt) else 0, 1),
                                     flagged_intervals=int(gap.sum()),
                                     flagged_span_h=round(float(dt[gap].sum()) / 3600, 2),
                                     flagged_share_pct=round(100 * float(dt[gap].sum()) / 3600 / span_h, 2) if span_h else np.nan))
                # --- noise reference ---
                if a.method == "itu80_sweep":
                    N = noise_itu80_sweep(M)
                elif a.method == "itu80_shape":
                    N, S = noise_itu80_shape(M, freqs); shapes.append(S)
                elif a.method == "itu80_time":
                    N = noise_itu80_time(M)
                elif a.method == "itu80_hour":
                    N, fb = noise_itu80_hour(M, t); fallback_n += fb
                else:
                    N = np.nanpercentile(M, 10, axis=0)[None, :]
                if N.shape[0] == 1:
                    floors.append(N[0])
                elif N.shape[1] == 1:
                    floors.append(np.full(K, float(lin_mean_db(N[:, 0], 0))))
                else:
                    floors.append(lin_mean_db(N, 0))
                dead_bins.append(low_bins(M))
                valid = ~np.isnan(M)
                valid_n += valid.sum(axis=0)
                for m in margins:
                    o = (M > N + m) & valid
                    occ_m[m] += o.sum(axis=0)
                    if m == a.thresh:
                        band_occ.append(100 * o.sum(axis=1) / np.maximum(valid.sum(axis=1), 1))
                        occ_store.append(o); brk_store.append(np.r_[True, gap])
                tt.append(t)
            t = tt[0].append(tt[1:]) if len(tt) > 1 else tt[0]
            floor = np.nanmedian(np.vstack(floors), axis=0)
            # bins with no valid sample are unknown (NaN), not idle (0 %)
            fco = {m: np.where(valid_n > 0, 100 * occ_m[m] / np.maximum(valid_n, 1), np.nan) for m in margins}
            duty = fco[a.thresh]
            for fr, dc, fl in zip(freqs, duty, floor):
                duty_rows.append(dict(node=SHORT.get(node, node), band=b, freq_mhz=round(fr, 4),
                                      floor_dBm=round(float(fl), 1), duty_pct=round(float(dc), 3)))
            for m in margins:
                sens_rows.append(dict(node=SHORT.get(node, node), band=b, margin_db=m,
                                      fbo_pct=round(float(np.nanmean(fco[m])), 3),
                                      active_bins=int((fco[m] > ACTIVE_PCT).sum()),
                                      median_bin_fco_pct=round(float(np.nanmedian(fco[m])), 3)))
            # --- busy / idle runs for active bins (Belfast stage 5) ---
            act = np.flatnonzero(duty > ACTIVE_PCT)
            for o, brk in zip(occ_store, brk_store):
                for k in act:
                    bu, idl = runs_1d(o[:, k], brk)
                    busy_runs[k] += bu; idle_runs[k] += idl
            rev = float(np.median([r["median_interval_s"] for r in gap_rows
                                   if r["node"] == SHORT.get(node, node) and r["band"] == b]))
            for k in act:
                bu = np.array(busy_runs[k]) * rev; idl = np.array(idle_runs[k]) * rev
                run_rows.append(dict(node=SHORT.get(node, node), band=b, freq_mhz=round(freqs[k], 4),
                                     fco_pct=round(float(duty[k]), 3), busy_runs=len(bu),
                                     busy_median_s=round(float(np.median(bu)), 1) if len(bu) else np.nan,
                                     busy_p90_s=round(float(np.percentile(bu, 90)), 1) if len(bu) else np.nan,
                                     idle_median_s=round(float(np.median(idl)), 1) if len(idl) else np.nan,
                                     single_sweep_busy_pct=round(100 * float((np.array(busy_runs[k]) == 1).mean()), 1) if len(bu) else np.nan))
            local = t.tz_convert("Europe/London")
            bo = pd.Series(np.concatenate(band_occ), index=local)
            heat[(node, b)] = bo.groupby([local.day_of_week, local.hour]).mean().unstack()
            hourly = bo.groupby(local.hour).mean()
            wk = bo[(local.day_of_week >= 4) & ((local.hour >= 22) | (local.hour < 3))].mean()
            day = bo[(local.day_of_week < 5) & (local.hour >= 9) & (local.hour < 17)].mean()
            summary.append(dict(node=SHORT.get(node, node), band=b, method=a.method, margin_db=a.thresh,
                                days=len(keep), bin_khz=round(keep[0][3], 1), bins=K, sweeps=len(t),
                                missing_samples_pct=round(100 * float(np.mean(missing)), 4),
                                shape_range_db=round(float(np.ptp(np.nanmedian(np.vstack(shapes), axis=0))), 2) if shapes else np.nan,
                                hour_fallback_pct=round(100 * fallback_n / max(len(t), 1), 2) if a.method == "itu80_hour" else np.nan,
                                low_bins_flagged=int(np.median(dead_bins)) if dead_bins else 0,   # reported, not excluded
                                median_noise_dBm=round(float(np.nanmedian(floor)), 1),
                                fbo_pct=round(float(np.nanmean(duty)), 3),
                                bins_without_data=int((valid_n == 0).sum()),
                                active_bins=int((duty > ACTIVE_PCT).sum()),
                                max_bin_fco_pct=round(float(np.nanmax(duty)), 2),
                                busiest_bin_mhz=round(float(freqs[np.nanargmax(duty)]), 4),
                                median_bin_fco_pct=round(float(np.nanmedian(duty)), 3),   # ~ false-alarm rate
                                fbo_weekday_9_17_pct=round(float(day), 3),
                                fbo_FriSat_night_22_03_pct=round(float(wk), 3),
                                busy_hour_local=int(hourly.idxmax()),
                                busy_hour_fbo_pct=round(float(hourly.max()), 3)))
            print(f"[ok] {node} {b}: {len(keep)} days, {K} bins", flush=True)

    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 25)
    s = pd.DataFrame(summary).sort_values(["band", "node"])
    s.to_csv(os.path.join(a.out, f"band_summary_{tag}.csv"), index=False)
    pd.DataFrame(duty_rows).to_csv(os.path.join(a.out, f"duty_per_bin_{tag}.csv"), index=False)
    sens = pd.DataFrame(sens_rows); sens.to_csv(os.path.join(a.out, f"margin_sensitivity_{a.method}.csv"), index=False)
    pd.DataFrame(gap_rows).to_csv(os.path.join(a.out, "gaps_per_day.csv"), index=False)
    pd.DataFrame(run_rows).to_csv(os.path.join(a.out, f"busy_idle_runs_{tag}.csv"), index=False)
    print(f"\n=== Band summary, {a.method} noise + {a.thresh:g} dB ===")
    print(s.to_string(index=False))
    print("\n=== FBO (%) vs margin ===")
    print(sens.pivot_table(index=["band", "node"], columns="margin_db", values="fbo_pct").round(2).to_string())

    dr = pd.DataFrame(duty_rows)
    for b, g in dr.groupby("band"):
        fig, ax = plt.subplots(figsize=(9, 3.2), dpi=200)
        for n, gg in g.groupby("node"):
            ax.plot(gg.freq_mhz, gg.duty_pct, lw=1, label=n)
        ax.set_xlabel("Frequency (MHz)"); ax.set_ylabel("FCO (%)")
        ax.set_title(f"{b}: FCO per bin ({a.method} noise + {a.thresh:g} dB)")
        ax.grid(alpha=0.3); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(a.out, f"fig_duty_{b}_{tag}.png")); plt.close(fig)
    for b, g in sens.groupby("band"):
        fig, ax = plt.subplots(figsize=(5, 3.2), dpi=200)
        for n, gg in g.groupby("node"):
            ax.plot(gg.margin_db, gg.fbo_pct, marker="o", lw=1, label=n)
        ax.axvline(a.thresh, ls=":", c="k"); ax.set_xlabel("Margin above noise reference (dB)")
        ax.set_ylabel("FBO (%)"); ax.set_title(f"{b}: margin sensitivity ({a.method})"); ax.grid(alpha=0.3)
        ax.legend(fontsize=7); fig.tight_layout()
        fig.savefig(os.path.join(a.out, f"fig_sensitivity_{b}_{a.method}.png")); plt.close(fig)
    for b in sorted({k[1] for k in heat}):
        items = [(n, heat[(n, bb)]) for (n, bb) in heat if bb == b]
        fig, axs = plt.subplots(1, len(items), figsize=(4.2 * len(items), 3), dpi=200, squeeze=False)
        vmax = max(np.nanmax(h.values) for _, h in items) or 1
        for ax, (n, h) in zip(axs[0], items):
            h = h.reindex(index=range(7), columns=range(24))
            im = ax.imshow(h.values, aspect="auto", cmap="viridis", vmin=0, vmax=vmax)
            ax.set_yticks(range(7)); ax.set_yticklabels(DAYS)
            ax.set_xticks(range(0, 24, 3)); ax.set_xlabel("Hour (UK local)")
            ax.set_title(SHORT.get(n, n), fontsize=9)
        fig.colorbar(im, ax=axs[0].tolist(), label="FBO (%)")
        fig.suptitle(f"{b}: hour x weekday ({a.method} noise + {a.thresh:g} dB)", fontsize=10, y=1.06)
        fig.savefig(os.path.join(a.out, f"fig_heat_{b}_{tag}.png"), bbox_inches="tight"); plt.close(fig)
    print(f"\nSaved in ./{a.out}/")


if __name__ == "__main__":
    main()
