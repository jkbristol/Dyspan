#!/bin/bash
# Simon Cotton's comment 2: the bin spacing changed on 13 Aug 2026 (61.04 -> 122.07 kHz).
# (The data files show 61.04 kHz up to and including 13 Aug and 122.07 kHz from 14 Aug.)
# A narrowband signal has ~3 dB more SNR in a 61 kHz bin, so part of a change across 13 Aug
# could be a resolution artefact. His two fixes, both done here:
#   (a) use only days with the same spacing as the baseline,
#   (b) re-bin the 61 kHz data to 122 kHz (linear mean of the fine bins) and compare all days.
# Nothing already in ~/dyspan or ~/dyspan_itu is changed; new caches and results get new names.
#
#   cd ~/dyspan_itu && source ~/dyspan/venv/bin/activate
#   bash run_rebin.sh quick                                  # steps 0-2, minutes
#   nohup bash run_rebin.sh fiesta > logs/rebin_fiesta.txt 2>&1 &   # step 3, re-reads the raw files (slow)
set -u
cd ~/dyspan_itu && mkdir -p logs results
NODES="Belfast-Computer-Science-Building Bristol-M-Shed Bristol-Bristol-Digital-Futures-Institute Bristol-HH-Wills-Physics-Laboratory"
FIESTA="2026-08-07 2026-08-08 2026-08-09"
AFTER="2026-08-14 2026-08-15 2026-08-16 2026-08-17 2026-08-18 2026-08-19 2026-08-20"
FBANDS="vhf_high_base vhf_high_mob vhf_low_base vhf_low_mob pmr446 uhf_pmr wifi24 cell_ul_800 cell_ul_900 cell_ul_1800 cell_ul_2100 cell_ul_2600"

spacing () {   # bin spacing of every file in a cache: as stored, and as recorded by the receiver
python - "$1" <<'PY'
import sys, glob, os, numpy as np
rows = []
for fn in sorted(glob.glob(os.path.join(sys.argv[1], "*.npz"))):
    z = np.load(fn, allow_pickle=True)
    nat = float(z["native_bin_khz"]) if "native_bin_khz" in z.files else float("nan")
    rows.append((os.path.basename(fn)[:-4], float(z["bin_khz"]), nat))
for r in rows: print(f"  {r[0]:<55} stored {r[1]:7.2f} kHz   native {r[2]:7.2f} kHz")
PY
}

if [ "${1:-quick}" = "quick" ]; then
  echo "===== 0. BIN SPACING PER FILE"
  for c in cache_airband_aug cache_fiesta_aug ~/dyspan/cache_all; do echo "--- $c"; spacing $c; done

  echo; echo "===== 1. FIESTA, SAME-SPACING BASELINE (a): normal days 4-6 and 10-13 Aug only (all 61 kHz), 14-20 Aug dropped"
  python code/fiesta_compare.py --cache cache_airband_aug cache_fiesta_aug --event-days $FIESTA \
     --windows 05-08,17-20 --margin 5 --focus 122.48 --exclude-days $AFTER --out results/fiesta_61only 2>&1 | grep -v "^\[ok\]"

  echo; echo "===== 2. BUSINESS RADIO, ORIGINAL CACHE: daily FBO before vs after the change (14 Aug)"
  python code/daily_fbo.py --cache ~/dyspan/cache_all --bands vhf_high_base uhf_pmr --change 2026-08-14 --out results/daily_fbo_orig.csv
  echo "===== QUICK DONE"
fi

if [ "${1:-}" = "fiesta" ]; then
  # The caches were made with max-hold re-gridding to 122 kHz, which keeps most of the
  # fine-bin advantage. Re-extract the 61 kHz days (to 13 Aug) with the linear mean; the 122 kHz
  # days (from 14 Aug) have one native bin per grid bin, so they are linked from the old caches.
  for c in airband fiesta; do
    mkdir -p cache_${c}_mean
    for f in cache_${c}_aug/*_2026-08-1[4-9].npz cache_${c}_aug/*_2026-08-20.npz; do ln -sf ../$f cache_${c}_mean/; done
  done
  mkdir -p cache_br_mean
  for f in ~/dyspan/cache_all/*_2026-08-1[4-9].npz ~/dyspan/cache_all/*_2026-08-2*.npz ~/dyspan/cache_all/*_2026-08-3*.npz ~/dyspan/cache_all/*_2026-09-*.npz; do ln -sf $f cache_br_mean/; done
  for n in $NODES; do
    python code/extract_band.py --nodes $n --start 2026-08-04 --end 2026-08-13 --bands airband \
       --target_khz 122.07 --regrid-mode mean --out cache_airband_mean
    python code/extract_band.py --nodes $n --start 2026-08-04 --end 2026-08-13 --bands $FBANDS \
       --target_khz 122.07 --regrid-mode mean --out cache_fiesta_mean
    python code/extract_band.py --nodes $n --start 2026-08-06 --end 2026-08-13 --bands vhf_high_base vhf_high_mob vhf_low_base vhf_low_mob pmr446 uhf_pmr \
       --target_khz 122.07 --regrid-mode mean --out cache_br_mean
  done
  echo; echo "===== 2b. BUSINESS RADIO, RE-BINNED (b): daily FBO before vs after 14 Aug"
  python code/daily_fbo.py --cache cache_br_mean --bands vhf_high_base uhf_pmr --change 2026-08-14 --out results/daily_fbo_mean122.csv
  echo; echo "===== 3. FIESTA, RE-BINNED (b): all normal days 4-20 Aug, 61 kHz days merged by linear mean"
  python code/fiesta_compare.py --cache cache_airband_mean cache_fiesta_mean --event-days $FIESTA \
     --windows 05-08,17-20 --margin 5 --focus 122.48 --out results/fiesta_mean122 2>&1 | grep -v "^\[ok\]"
  echo; echo "===== 3b. same, normal days 4-6 and 10-13 Aug only"
  python code/fiesta_compare.py --cache cache_airband_mean cache_fiesta_mean --event-days $FIESTA \
     --windows 05-08,17-20 --margin 5 --focus 122.48 --exclude-days $AFTER --out results/fiesta_mean122_61only 2>&1 | grep -v "^\[ok\]"
  echo "===== FIESTA DONE"
fi
