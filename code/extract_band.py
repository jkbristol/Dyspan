#!/usr/bin/env python3
"""
Extract whole frequency bands (all bins) from JOINER NSF daily files, for the
taxi / Business Radio analysis. Power is stored per sweep and per bin, rounded
to 0.5 dB (uint8) to keep the cache small (~10-20 MB per node-day).

Default bands (MHz):
  vhf_high_base   165.0 - 168.3   (Business Radio VHF High, base TX - main taxi band)
  vhf_high_mob    169.8 - 173.1   (mobile TX, +4.8 MHz)
  vhf_low_base     85.0 -  87.5   (older Belfast taxi assignments)
  vhf_low_mob      71.5 -  77.5
  pmr446          446.0 - 446.2   (licence-exempt control band)
  uhf_pmr         425.0 - 470.0   (UHF Business Radio / on-site PMR, run with --bands uhf_pmr)

  python extract_band.py --nodes Bristol-M-Shed Belfast-Computer-Science-Building \
      --start 2026-08-01 --end 2026-08-28 --out cache_taxi
"""
import argparse, os, time
from datetime import date, timedelta
import numpy as np
import h5py
from extract_channel import ROOT, find_file, to_mhz, decode_times

BANDS = {"vhf_high_base": (165.0, 168.3), "vhf_high_mob": (169.8, 173.1),
         "vhf_low_base": (85.0, 87.5), "vhf_low_mob": (71.5, 77.5),
         "pmr446": (446.0, 446.2),
         "uhf_pmr": (425.0, 470.0),   # UHF on-site / Business Radio (includes 433 MHz ISM and 446 PMR446)
         "wifi24": (2400.0, 2483.5),  # 2.4 GHz Wi-Fi (channels 1-13), as in Aditya's analysis
         "airband": (118.0, 137.0),   # aeronautical VHF, includes the ballooning channel 122.475/122.480 MHz
         # mobile uplink (phones transmitting); downlink is always on, so it is not useful for occupancy
         "cell_ul_800": (832.0, 862.0), "cell_ul_900": (880.0, 915.0),
         "cell_ul_1800": (1710.0, 1785.0), "cell_ul_2100": (1920.0, 1980.0),
         "cell_ul_2600": (2500.0, 2570.0)}
Q_OFFSET, Q_STEP = -140.0, 0.5            # uint8 code k -> dBm = -140 + 0.5*k


MISSING_CODE = 0                          # code 0 = no measurement in this bin (never a measured value)


def quant(x):
    q = np.clip(np.round((x - Q_OFFSET) / Q_STEP), 1, 255)
    return np.where(np.isnan(x), MISSING_CODE, q).astype(np.uint8)


def regrid(block, fbins, f1, target_mhz, mode="max"):
    """Merge fine bins onto a common grid starting at f1 with spacing target_mhz.
    mode "max": max-hold of the fine bins (original behaviour).
    mode "mean": linear (mW) mean of the fine bins, i.e. the power a wider bin would see; a
    narrowband signal then loses the ~3 dB SNR advantage of the finer bins (61 -> 122 kHz)."""
    g = np.floor((fbins - f1) / target_mhz + 1e-9).astype(int)
    ng = g.max() + 1
    out = np.full((block.shape[0], ng), np.nan, dtype=np.float32)   # no data -> missing, not a value
    for k in range(ng):
        m = g == k
        if m.any():
            if mode == "mean":
                out[:, k] = 10.0 * np.log10(np.mean(10.0 ** (block[:, m].astype(np.float64) / 10.0), axis=1))
            else:
                out[:, k] = block[:, m].max(axis=1)
    return out, f1 + target_mhz * (np.arange(ng) + 0.5)


def extract(fn, bands, target_khz=None, regrid_mode="max"):
    out = {}
    with h5py.File(fn, "r") as f:
        c = f["columns"]
        s, e = to_mhz(c["start_frequency"][:]), to_mhz(c["end_frequency"][:])
        n = np.asarray(c["values_length"][:] if "values_length" in c
                       else f["arrays/values_length"][:], int)
        t = decode_times(c["timestamp"][:])
        vals = f["arrays/values"]
        # use the most common sweep setting; drop rows with other settings
        cfg = np.round(s, 4) * 1e9 + np.round(e, 4) * 1e2 + n
        keys, cnt = np.unique(cfg, return_counts=True)
        main = keys[cnt.argmax()]
        rows = np.where(cfg == main)[0]
        s0, e0, n0 = s[rows[0]], e[rows[0]], n[rows[0]]
        step = (e0 - s0) / (n0 - 1)
        r0, r1 = rows.min(), rows.max() + 1
        sel = rows - r0
        if target_khz and step * 1e3 > target_khz * 1.05:
            raise ValueError(f"file resolution {step*1e3:.1f} kHz is coarser than target {target_khz} kHz")
        for name, (f1, f2) in bands.items():
            lo = max(int(np.ceil((f1 - s0) / step)), 0)
            hi = min(int(np.floor((f2 - s0) / step)) + 1, n0)
            if hi <= lo:
                continue
            block = vals[r0:r1, lo:hi][sel]
            fb = s0 + step * np.arange(lo, hi)
            if target_khz:
                block, fb = regrid(block, fb, f1, target_khz / 1e3, regrid_mode)
            out[name] = dict(q=quant(block), f=fb)
        meta = dict(node=str(f.attrs.get("node_name", "")), date=str(f.attrs.get("date", "")),
                    bin_khz=float(target_khz) if target_khz else step * 1e3, native_bin_khz=step * 1e3, sweeps_used=len(rows), sweeps_total=len(n),
                    n_configs=len(keys), regrid_mode=regrid_mode if target_khz else "none")
    return t[rows], out, meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nodes", nargs="+", required=True)
    ap.add_argument("--start", required=True); ap.add_argument("--end", required=True)
    ap.add_argument("--bands", nargs="+", default=list(BANDS), help="subset of band names")
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--target_khz", type=float, default=None,
                    help="merge bins onto a common grid (e.g. 122.07) so nodes/days match; "
                         "days coarser than this are skipped")
    ap.add_argument("--regrid-mode", choices=["max", "mean"], default="max",
                    help="how fine bins are merged onto the --target_khz grid (default max-hold, as before)")
    ap.add_argument("--out", default="cache_taxi")
    a = ap.parse_args()
    bands = {k: BANDS[k] for k in a.bands}
    os.makedirs(a.out, exist_ok=True)
    for node in a.nodes:
        d = date.fromisoformat(a.start)
        while d <= date.fromisoformat(a.end):
            fn = find_file(a.root, node, d)
            outp = os.path.join(a.out, f"{node}_{d}.npz")
            if fn is None:
                print(f"[skip] {node} {d}: no file")
            elif os.path.exists(outp):
                print(f"[cached] {node} {d}")
            else:
                t0 = time.time()
                try:
                    t, res, m = extract(fn, bands, a.target_khz, a.regrid_mode)
                    payload = {"t": t.values.astype("datetime64[ms]"), **m}
                    for b, v in res.items():
                        payload[f"{b}__q"] = v["q"]; payload[f"{b}__f"] = v["f"]
                    np.savez_compressed(outp, **payload)
                    print(f"[done] {node} {d}: {m['sweeps_used']}/{m['sweeps_total']} sweeps, "
                          f"native {m['native_bin_khz']:.1f} kHz -> {m['bin_khz']:.1f} kHz, bands {list(res)}, "
                          f"{time.time()-t0:.0f}s", flush=True)
                except Exception as ex:
                    print(f"[skip] {node} {d}: {ex}", flush=True)
            d += timedelta(days=1)


if __name__ == "__main__":
    main()
