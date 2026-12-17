#!/usr/bin/env python3
"""
Re-bin fine-spacing sweeps onto a coarser frequency grid (e.g. 61.04 kHz -> 122.07 kHz bins).

The bin spacing of the JOINER NSF sweeps changed on 13 Aug 2026 (61.04 -> 122.07 kHz).
A narrowband signal has about 3 dB more SNR in a 61 kHz bin, so occupancy measured before
and after the change is not directly comparable. Re-binning puts both on the same grid:

  * each fine bin covers [f - w/2, f + w/2] (w = fine spacing),
  * each coarse bin covers [F - W/2, F + W/2] (W = coarse spacing),
  * the coarse power is the overlap-weighted LINEAR (mW) mean of the fine bins.

A coarse bin is missing (NaN) if any fine bin that overlaps it is missing, or if the fine
bins do not cover it completely (band edges). Nothing else is changed.
"""
import numpy as np

from analyse_band import Q_STEP, Q_OFFSET, MISSING_CODE


def to_db(q):
    """Cache codes (uint8) -> dBm, missing -> NaN."""
    return np.where(q == MISSING_CODE, np.nan, q.astype(np.float32) * Q_STEP + Q_OFFSET)


def weights(f_fine, w_fine, f_coarse, w_coarse):
    """(n_coarse, n_fine) overlap fractions; rows sum to 1 where the coarse bin is fully covered."""
    lo_f, hi_f = f_fine - w_fine / 2, f_fine + w_fine / 2
    lo_c, hi_c = f_coarse - w_coarse / 2, f_coarse + w_coarse / 2
    ov = np.minimum(hi_c[:, None], hi_f[None, :]) - np.maximum(lo_c[:, None], lo_f[None, :])
    return np.clip(ov, 0, None) / w_coarse


def rebin_db(M, f_fine_mhz, w_fine_khz, f_coarse_mhz, w_coarse_khz):
    """M: (n_sweeps, n_fine) dBm (NaN = missing). Returns (n_sweeps, n_coarse) dBm."""
    W = weights(np.asarray(f_fine_mhz, float) * 1000, w_fine_khz,
                np.asarray(f_coarse_mhz, float) * 1000, w_coarse_khz)       # kHz units
    covered = np.isclose(W.sum(1), 1.0, atol=1e-3)
    lin = 10.0 ** (M.astype(np.float64) / 10.0)
    miss = np.isnan(lin)
    out = np.where(miss, 0.0, lin) @ W.T                                       # weighted linear mean
    bad = (miss.astype(np.float64) @ (W.T > 0)) > 0                            # any missing contributor
    out[:, ~covered] = np.nan
    out[bad] = np.nan
    with np.errstate(divide="ignore"):
        return (10.0 * np.log10(out)).astype(np.float32)


def coarse_grid(parts, target_khz, tol=0.25):
    """Grid of the parts already at the target spacing (union of their bin centres, MHz).
    If there are none, a grid with the target spacing is built from the fine parts."""
    keys = sorted({int(round(f * 1000)) for p in parts if abs(p[3] - target_khz) <= tol * target_khz for f in p[2]})
    if keys:
        return np.array(keys) / 1000.0
    f = np.concatenate([np.asarray(p[2], float) for p in parts])
    return np.arange(f.min(), f.max() + 1e-9, target_khz / 1000.0)


def rebin_parts(parts, target_khz, tol=0.25):
    """parts: list of (t, q_uint8, freqs_mhz, bin_khz) from analyse_band.load.
    Returns a list of (t, M_dBm_float, freqs_mhz, bin_khz), all at the target spacing.
    Parts already at the target spacing are only converted to dBm."""
    grid = coarse_grid(parts, target_khz, tol)
    out = []
    for t, q, f, bk in parts:
        M = to_db(q)
        if abs(bk - target_khz) <= tol * target_khz:
            out.append((t, M, np.asarray(f, float), bk))
        elif bk < target_khz:
            f = np.asarray(f, float)
            g = grid[(grid >= f.min()) & (grid <= f.max())]
            out.append((t, rebin_db(M, f, bk, g, target_khz), g, target_khz))
        else:
            raise ValueError(f"part with {bk} kHz bins is coarser than the target {target_khz} kHz")
    return out


if __name__ == "__main__":
    # self-test: flat noise stays flat; a narrowband tone in one 61 kHz bin loses 3 dB vs the noise
    f61 = np.arange(0, 100) * 0.06104 + 122.0
    g = np.arange(1, 49) * 0.12207 + 122.0
    M = np.full((1, 100), -100.0, np.float32)
    R = rebin_db(M, f61, 61.04, g, 122.07)
    print("flat noise -> ", np.nanmin(R), np.nanmax(R))
    k = 40; M[0, k] = -80.0
    R = rebin_db(M, f61, 61.04, g, 122.07)
    print("tone 20 dB above noise in one 61 kHz bin -> peak after re-binning:", round(float(np.nanmax(R)) + 100, 2), "dB above noise")
