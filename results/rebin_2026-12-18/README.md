# Full re-bin results (18 Dec 2026)

Produced by `scripts/run_rebin.sh` (tmux session `rebin`, finished 18 Dec 2026 08:19). Copied from the
processing server output in `~/dyspan_itu/results/`; values are exactly as printed there.

- **orig**: original caches; 61 kHz days put on the 122.07 kHz grid with max-hold.
- **mean122**: re-extracted caches; 61 kHz days put on the 122.07 kHz grid with the linear mean
  (`extract_band.py --regrid-mode mean`).
- before/after = the `period` labels in `daily_fbo_*.csv` (bin spacing changed on 14 Aug 2026; file covers 6 Aug - 3 Sep 2026).

## daily_fbo_before_after_compare.csv
Mean daily FBO (%) before/after 14 Aug, original vs mean re-bin. The "after" values hardly change
(already 122 kHz); only "before" drops. Every before-to-after change keeps its sign on a common grid
and UHF PMR rises are larger (0.77-3.10 pp vs 0.35-2.39 pp), so the 14 Aug changes are not a bin-spacing effect.

## fiesta_mean122_61only_ballooning.csv
Fiesta vs normal days at the same 61 kHz spacing (normal days 6, 10-13 Aug), mean regrid.
Ballooning channel 122.456 MHz at M Shed in launch windows: 1.448 % vs 0.009 %
(max-hold version in the DySPAN paper: 1.479 % vs 0.011 %). Belfast stays at 0 %.
HH Wills has no data on 7-9 Aug, so it has no Fiesta days in this run.
Only the rows shown here were copied; the full `fiesta_summary.csv` and figures remain on the server.
