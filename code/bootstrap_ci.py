#!/usr/bin/env python3
"""Confidence intervals for before/after changes in daily band occupancy.

Input: one or more daily FBO files with columns node, band, day, fbo, period
(period = "before" / "after"), e.g. results/daily_fbo_orig.csv and
results/daily_fbo_mean122.csv.

Sweeps within a day are strongly correlated, so the day is the resampling unit.
Days are resampled with replacement within each period (moving blocks of
--block consecutive days, default 1 = independent days) and the before/after
difference of the mean daily FBO is recomputed for each replicate.

Output: one row per file, node and band with the mean before and after, the
change, its percentile confidence interval and the share of replicates in which
the change keeps its sign.

Example:
  python code/bootstrap_ci.py results/daily_fbo_orig.csv results/daily_fbo_mean122.csv \
      --out results/daily_fbo_bootstrap_ci.csv
"""
import argparse
import numpy as np
import pandas as pd


def block_resample(values, block, rng):
    """Moving-block bootstrap of a 1-D series, same length as the input."""
    n = len(values)
    if n == 0:
        return values
    b = max(1, min(block, n))
    starts = rng.integers(0, n - b + 1, size=int(np.ceil(n / b)))
    idx = np.concatenate([np.arange(s, s + b) for s in starts])[:n]
    return values[idx]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+")
    ap.add_argument("--n-boot", type=int, default=10000)
    ap.add_argument("--block", type=int, default=1, help="block length in days")
    ap.add_argument("--level", type=float, default=0.95)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    rng = np.random.default_rng(a.seed)
    lo_q, hi_q = (1 - a.level) / 2, 1 - (1 - a.level) / 2
    rows = []
    for f in a.files:
        d = pd.read_csv(f)
        d["day"] = pd.to_datetime(d["day"])
        d = d.sort_values("day")
        for (node, band), g in d.groupby(["node", "band"]):
            b = g.loc[g.period == "before", "fbo"].to_numpy()
            af = g.loc[g.period == "after", "fbo"].to_numpy()
            if len(b) < 2 or len(af) < 2:
                continue
            diff = af.mean() - b.mean()
            reps = np.empty(a.n_boot)
            for i in range(a.n_boot):
                reps[i] = (block_resample(af, a.block, rng).mean()
                           - block_resample(b, a.block, rng).mean())
            same_sign = np.mean(np.sign(reps) == np.sign(diff)) if diff != 0 else np.nan
            rows.append(dict(file=f, node=node, band=band,
                             n_before=len(b), n_after=len(af),
                             mean_before=b.mean(), mean_after=af.mean(),
                             change=diff,
                             ci_low=np.quantile(reps, lo_q), ci_high=np.quantile(reps, hi_q),
                             share_same_sign=same_sign))
    out = pd.DataFrame(rows).round(3)
    pd.set_option("display.width", 220)
    pd.set_option("display.max_rows", 500)
    print(f"{a.n_boot} replicates, block = {a.block} day(s), {int(a.level*100)} % percentile intervals")
    print(out.to_string(index=False))
    if a.out:
        out.to_csv(a.out, index=False)
        print("Saved", a.out)


if __name__ == "__main__":
    main()
