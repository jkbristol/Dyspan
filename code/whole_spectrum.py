#!/usr/bin/env python3
"""
Whole-sweep occupancy (10 MHz - 8 GHz) for the event weeks, ITU-R SM.2256 style.

Method (same rule as the band analysis, applied block by block):
  * every sweep is put on a common 122.07 kHz grid (finer files are merged with max-hold);
  * the sweep is split into 10 MHz blocks;
  * in each block and each sweep, the noise level is the linear mean of the
    quietest 20 % of the bins of that block;
  * a bin is busy if it is more than MARGIN dB (default 5) above that level.

Per node and day it saves, for each local hour (Europe/London) and each 10 MHz block:
  busy[h, b]   number of busy bin-samples
  valid[h, b]  number of measured bin-samples
  sweeps[h]    number of sweeps recorded in that hour
and a histogram of received power (0.5 dB steps) per block, for the CDF.
Nothing is filled in: hours without sweeps stay at zero samples.

Step 1 (per node-day, slow, run on the server):
  python code/whole_spectrum.py extract --nodes Bristol-M-Shed ... \
      --start 2026-08-04 --end 2026-08-10 --out results/whole/cache
Step 2 (fast): see plot_event_weeks.py
"""
import argparse, os, sys, time
from datetime import date, timedelta
import numpy as np
import h5py

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extract_channel import ROOT, find_file, to_mhz, decode_times

GRID_KHZ = 122.0703125          # common grid
BLOCK_MHZ = 10.0                # heat-map / noise block
F_LO, F_HI = 10.0, 8000.0       # MHz
NOISE_FRACTION = 0.20           # ITU 80 % method: quietest 20 % of bins
HIST_LO, HIST_STEP, HIST_N = -140.0, 0.5, 260   # power histogram -140 ... -10 dBm
ROWS_PER_CHUNK = 300


def lin_mean_db(x, axis):
    return 10.0 * np.log10(np.nanmean(10.0 ** (x / 10.0), axis=axis))


def grid_edges(fbins):
    """Column groups that fall in the same 122 kHz grid cell (bins are contiguous and sorted)."""
    g = np.floor((fbins - F_LO) / (GRID_KHZ / 1e3) + 1e-9).astype(int)
    keep = (g >= 0) & (fbins < F_HI)
    idx = np.flatnonzero(keep)
    gk = g[idx]
    starts = idx[np.r_[0, np.flatnonzero(np.diff(gk)) + 1]]
    cells = gk[np.r_[0, np.flatnonzero(np.diff(gk)) + 1]]
    return starts, cells, idx.max() + 1


def block_layout(cells):
    """Map grid cells to 10 MHz blocks, padded to equal length for vectorised sorting."""
    fc = F_LO + (cells + 0.5) * GRID_KHZ / 1e3
    blk = np.floor((fc - F_LO) / BLOCK_MHZ).astype(int)
    nblk = int(np.ceil((F_HI - F_LO) / BLOCK_MHZ))
    width = np.bincount(blk, minlength=nblk).max()
    pos = np.zeros_like(blk)
    for b in np.unique(blk):
        m = blk == b
        pos[m] = np.arange(m.sum())
    return blk, pos, nblk, width


def process_file(fn, margin):
    with h5py.File(fn, "r") as f:
        c = f["columns"]
        s, e = to_mhz(c["start_frequency"][:]), to_mhz(c["end_frequency"][:])
        n = np.asarray(c["values_length"][:] if "values_length" in c else f["arrays/values_length"][:], int)
        t = decode_times(c["timestamp"][:])
        vals = f["arrays/values"]
        cfg = np.round(s, 4) * 1e9 + np.round(e, 4) * 1e2 + n
        keys, cnt = np.unique(cfg, return_counts=True)
        rows = np.flatnonzero(cfg == keys[cnt.argmax()])          # most common sweep setting only
        s0, e0, n0 = s[rows[0]], e[rows[0]], n[rows[0]]
        step = (e0 - s0) / (n0 - 1)
        fbins = s0 + step * np.arange(n0)
        starts, cells, ncol = grid_edges(fbins)
        blk, pos, nblk, width = block_layout(cells)
        hours = t[rows].tz_convert("Europe/London").hour.values

        busy = np.zeros((24, nblk), np.int64); valid = np.zeros((24, nblk), np.int64)
        sweeps = np.zeros(24, np.int64); hist = np.zeros((nblk, HIST_N), np.int64)
        for k in range(0, len(rows), ROWS_PER_CHUNK):
            rr = rows[k:k + ROWS_PER_CHUNK]
            raw = vals[rr.min():rr.max() + 1, :ncol][rr - rr.min()].astype(np.float32)
            raw[~np.isfinite(raw)] = np.nan
            G = np.fmax.reduceat(raw, starts, axis=1)               # max-hold onto 122 kHz grid (NaN-aware)
            P = np.full((len(rr), nblk, width), np.nan, np.float32)
            P[:, blk, pos] = G
            nval = np.sum(~np.isnan(P), axis=2)                      # measured bins per block
            keep = np.maximum(1, (NOISE_FRACTION * nval).astype(int))
            S = np.sort(P, axis=2)                                   # NaN last
            low = np.where(np.arange(width)[None, None, :] < keep[:, :, None], S, np.nan)
            noise = lin_mean_db(low, axis=2)                         # (sweeps, blocks)
            noise[nval == 0] = np.nan
            b = P > (noise[:, :, None] + margin)                     # NaN compares False
            hh = hours[k:k + ROWS_PER_CHUNK]
            np.add.at(busy, hh, b.sum(axis=2))
            np.add.at(valid, hh, nval)
            np.add.at(sweeps, hh, 1)
            q = np.floor((P - HIST_LO) / HIST_STEP)
            ok = ~np.isnan(q)
            qi = np.clip(q[ok], 0, HIST_N - 1).astype(np.int64)
            bi = np.broadcast_to(np.arange(nblk)[None, :, None], P.shape)[ok]
            np.add.at(hist, (bi, qi), 1)
        f_blocks = F_LO + BLOCK_MHZ * (np.arange(nblk) + 0.5)
        meta = dict(native_khz=step * 1e3, sweeps_used=len(rows), sweeps_total=len(n))
    return dict(busy=busy, valid=valid, sweeps=sweeps, hist=hist, f_blocks=f_blocks), meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["extract"])
    ap.add_argument("--nodes", nargs="+", required=True)
    ap.add_argument("--start", required=True); ap.add_argument("--end", required=True)
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--margin", type=float, default=5.0)
    ap.add_argument("--out", default="results/whole/cache")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    for node in a.nodes:
        d = date.fromisoformat(a.start)
        while d <= date.fromisoformat(a.end):
            fn = find_file(a.root, node, d)
            outp = os.path.join(a.out, f"{node}_{d}_m{a.margin:g}.npz")
            if fn is None:
                print(f"[skip] {node} {d}: no file", flush=True)
            elif os.path.exists(outp):
                print(f"[cached] {node} {d}", flush=True)
            else:
                t0 = time.time()
                try:
                    res, m = process_file(fn, a.margin)
                    np.savez_compressed(outp, **res, margin=a.margin, **m)
                    occ = res["busy"].sum() / max(res["valid"].sum(), 1) * 100
                    print(f"[done] {node} {d}: {m['sweeps_used']}/{m['sweeps_total']} sweeps, "
                          f"native {m['native_khz']:.1f} kHz, whole-sweep occupancy {occ:.2f} %, "
                          f"{time.time()-t0:.0f}s", flush=True)
                except Exception as ex:
                    print(f"[error] {node} {d}: {ex}", flush=True)
            d += timedelta(days=1)


if __name__ == "__main__":
    main()
