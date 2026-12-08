#!/usr/bin/env python3
"""
Run the Belfast colleague's Wi-Fi pipeline (stages 1, 3, 4, 5, 6) on OUR cached taxi bands,
so its results can be compared with analyse_band.py on identical input.

For every node and band in the cache it:
  1. writes one HDF5 file per day in the format the Belfast code expects
     (arrays/values, arrays/values_length, columns/timestamp, columns/start_frequency, ...),
     using the same days, bin grid and 0.5 dB values as analyse_band.py
  2. copies the Belfast scripts and changes only what their code guide says to change:
     the data folder, the channel definitions (here: analysis blocks), and the margin
  3. runs the stages (unless --no-run)

  python run_belfast_code.py --cache cache_all --belfast-code "Belfast/Code WiFi" \
      --margin 5 --out runs_belfast

Their method: noise reference per sweep from the lowest 20 % of ALL bins of the band (no dead-bin
exclusion), occupied if power > noise + margin, block occupied if > 50 % of its bins are occupied.
"""
import argparse, os, re, shutil, subprocess, sys
import numpy as np
import pandas as pd
from analyse_band import load, Q_OFFSET, Q_STEP, SHORT, MISSING_CODE

STAGES = ["stage1.py", "stage3.py", "stage4.py", "stage5.py", "stage6.py"]
MIN_BINS = 10           # with fewer bins the lowest-20 % noise reference is not meaningful


def blocks_for(freqs):
    """Analysis blocks inside the measured bin centres: 1 MHz for narrow bands, 5 MHz for wide ones."""
    f0, f1 = float(freqs[0]), float(freqs[-1])
    w = 1.0 if f1 - f0 < 10 else 5.0
    out, lo = [], f0
    while lo < f1:
        hi = min(lo + w, f1)
        if ((freqs >= lo) & (freqs < hi)).sum() >= 2:
            out.append((round(lo, 6), round(hi, 6)))
        lo += w
    return out


def sub(pattern, repl, text, name, flags=re.S | re.M):
    new, n = re.subn(pattern, lambda m: repl, text, flags=flags)
    if n == 0:
        raise RuntimeError(f"could not patch '{pattern[:40]}...' in {name}")
    return new


def patch(src, dst_code, data_dir, blocks, margin, margins):
    os.makedirs(dst_code, exist_ok=True)
    margins = sorted(set(margins) | {margin})
    chan = "" if blocks is None else "{\n" + "".join(f'    "Block {i+1}": ({lo}, {hi}),\n' for i, (lo, hi) in enumerate(blocks)) + "}\n"
    for fn in STAGES:
        s = open(os.path.join(src, fn), encoding="utf-8").read()
        dpath = f'Path(r"{os.path.abspath(data_dir)}")'
        if fn == "stage3.py":
            s = sub(r"^data_folder = \(\n.*?\n\)", f"data_folder = {dpath}", s, fn)
            s = sub(r"^margin_db = [\d.]+", f"margin_db = {margin}", s, fn)
            if blocks is not None:
              s = sub(r"^channels = np\.arange\(1, 14\)\ncentres_mhz = .*?\nlower_mhz = .*?\nupper_mhz = .*?\n",
                    f"channels = np.arange(1, {len(blocks)+1})\n"
                    f"lower_mhz = np.array({[b[0] for b in blocks]})\n"
                    f"upper_mhz = np.array({[b[1] for b in blocks]})\n"
                    f"centres_mhz = (lower_mhz + upper_mhz) / 2\n", s, fn)
            if blocks is not None:
              s = s.replace('"Wi-Fi channel"', '"Analysis block"').replace("Pooled 20 MHz channel", "Pooled block")
        else:
            s = sub(r"^DATA_FOLDER = \(\n.*?\n\)", f"DATA_FOLDER = {dpath}", s, fn)
            if fn != "stage1.py" and blocks is not None:
                s = sub(r"^CHANNELS_MHZ = \{.*?\n\}\n", "CHANNELS_MHZ = " + chan, s, fn)
            if fn in ("stage4.py", "stage5.py"):
                s = sub(r"^MARGIN_DB = [\d.]+", f"MARGIN_DB = {margin}", s, fn)
            if fn == "stage6.py":
                s = sub(r"^BASE_MARGIN_DB = [\d.]+", f"BASE_MARGIN_DB = {margin}", s, fn)
                s = sub(r"^MARGINS_DB = \[.*?\]", f"MARGINS_DB = {margins}", s, fn)
        open(os.path.join(dst_code, fn), "w", encoding="utf-8").write(s)


def export(node, band, parts, data_dir, start=None, end=None):
    import h5py
    os.makedirs(data_dir, exist_ok=True)
    bk = pd.Series([p[3] for p in parts]).round(1)
    keep = [p for p, k in zip(parts, bk) if k == bk.mode()[0]]
    day_of = lambda p: str(pd.DatetimeIndex(p[0]).min().date())
    keep = [p for p in keep if (start is None or day_of(p) >= start) and (end is None or day_of(p) <= end)]
    if not keep:
        return np.array([]), 0
    # their code needs the same bins in every file: use bins present on every day
    # and that hold a measurement in every sweep (their code stops on missing values);
    # bins dropped here are reported, never filled with a value
    def measured(p):
        ok = (p[1] != MISSING_CODE).all(axis=0)
        return {int(round(f * 1000)) for f, g in zip(p[2], ok) if g}
    allbins = set.union(*[{int(round(f * 1000)) for f in p[2]} for p in keep])
    common = set.intersection(*[measured(p) for p in keep])
    if len(common) < len(allbins):
        print(f"  [note] {node} {band}: {len(allbins) - len(common)} of {len(allbins)} bins have missing samples "
              f"and are left out of the Belfast-code input")
    keys = np.array(sorted(common))
    freqs = keys / 1000.0
    sp = np.diff(freqs)
    if len(sp) and np.ptp(sp) > 0.01 * np.median(sp):
        print(f"  [warn] {node} {band}: bins not equally spaced; their linspace frequency axis will be approximate")
    for p in keep:
        idx = {int(round(f * 1000)): i for i, f in enumerate(p[2])}
        cols = [idx[k] for k in keys]
        V = p[1][:, cols].astype(np.float32) * Q_STEP + Q_OFFSET
        t = pd.DatetimeIndex(p[0])
        t = t.tz_convert("UTC") if t.tz is not None else t.tz_localize("UTC")
        o = np.argsort(t.values); t = t[o]; V = V[o]
        n = len(t)
        day = str(t[0].date())
        fn = os.path.join(data_dir, f"{SHORT.get(node, node).replace(' ', '_')}_{day}_{band}.h5")
        with h5py.File(fn, "w") as h:
            h.create_dataset("arrays/values", data=V, compression="gzip", compression_opts=4)
            h["arrays/values_length"] = np.full(n, V.shape[1], dtype=np.int64)
            h.create_dataset("columns/timestamp", data=[x.isoformat() for x in t],
                             dtype=h5py.string_dtype("utf-8"))
            h["columns/start_frequency"] = np.full(n, freqs[0] * 1e6)
            h["columns/end_frequency"] = np.full(n, freqs[-1] * 1e6)
            h["columns/resolution_bandwidth"] = np.full(n, p[3] * 1e3)
            h["columns/accumulation_count"] = np.zeros(n, dtype=np.int64)
            # in the portal files these three are numeric codes (their stage 1 checks np.isfinite on them);
            # the codes are only reported by their code, never used in the calculation. Values: dBm, cache, this node
            for k in ("unit", "processing", "node_id"):
                h[f"columns/{k}"] = np.ones(n, dtype=np.int64)
    return freqs, len(keep)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    ap.add_argument("--belfast-code", required=True, help='folder with stage1.py ... stage6.py ("Code WiFi")')
    ap.add_argument("--margin", type=float, default=5.0)
    ap.add_argument("--margins", type=float, nargs="+", default=[3, 4, 5, 6, 7, 8, 10])
    ap.add_argument("--bands", nargs="+", default=None)
    ap.add_argument("--out", default="runs_belfast")
    ap.add_argument("--start", default=None, help="first day YYYY-MM-DD (default: all cached days)")
    ap.add_argument("--end", default=None, help="last day YYYY-MM-DD")
    ap.add_argument("--no-run", action="store_true", help="only export data and patch scripts")
    a = ap.parse_args()
    data = load(a.cache, a.bands)
    for node, bands in data.items():
        for band, parts in bands.items():
            root = os.path.join(a.out, SHORT.get(node, node).replace(" ", "_"), band)
            freqs, ndays = export(node, band, parts, os.path.join(root, "data"), a.start, a.end)
            if len(freqs) < MIN_BINS:
                print(f"[skip] {node} {band}: only {len(freqs)} bins, too few for a lowest-20 % noise reference")
                continue
            # Wi-Fi keeps Aditya's own channel list (channels 1-13); other bands get analysis blocks
            blocks = None if band == "wifi24" else blocks_for(freqs)
            patch(a.belfast_code, os.path.join(root, "code"), os.path.join(root, "data"),
                  blocks, a.margin, a.margins)
            print(f"[ready] {node} {band}: {ndays} days, {len(freqs)} bins, {'Wi-Fi channels 1-13' if blocks is None else str(len(blocks)) + ' blocks'} -> {root}", flush=True)
            if a.no_run:
                continue
            for st in STAGES:
                r = subprocess.run([sys.executable, st], cwd=os.path.join(root, "code"),
                                   capture_output=True, text=True)
                status = "ok" if r.returncode == 0 else f"FAILED: {r.stderr.strip().splitlines()[-1] if r.stderr.strip() else r.returncode}"
                print(f"   {st}: {status}", flush=True)
    print(f"\nDone. Each run's outputs are in {a.out}/<node>/<band>/code/stage*_*/")


if __name__ == "__main__":
    main()
