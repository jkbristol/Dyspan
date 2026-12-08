# DySPAN 2027: A Tale of Two Cities

Analysis code for the DySPAN 2027 paper *"A Tale of Two Cities: Real Measurements and Spectrum Usage Analysis in Bristol and Belfast"* (EDAS #1571389618).

Data come from the JOINER National Spectrum Facility: four rooftop CRFS RFeye nodes, Default mission only. Raw data, caches and licence files stay on the post-processing server and are **not** in this repo.

See [`NOTES.md`](NOTES.md) for what was done, which script produced which result in the paper, and what is still open.

## Layout

| Path | What it is |
|---|---|
| `code/` | Python analysis scripts |
| `scripts/` | Shell scripts that run them. On the server they sit at the top of `~/dyspan_itu/` (they call `code/...`) |

Aditya Pawar's (QUB) Belfast scripts are used by `run_belfast_code.py` but are **not** included here. They are his code.

## How to run on the server

```bash
cd ~/dyspan_itu && source ~/dyspan/venv/bin/activate
bash run.sh            # taxi bands, all nodes
bash run_whole.sh      # whole-sweep occupancy per week (Table II, Fig 2)
bash run_fiesta.sh     # Balloon Fiesta comparison (Figs 5-6)
bash review_checks.sh  # control weekend + 13 Aug bin-spacing check
bash run_mela.sh       # Belfast Mela recompute at 5 dB and 4 dB
```

Long runs: start them inside `tmux` so they keep going if the connection drops.

## Scripts (`code/`)

| Script | Does |
|---|---|
| `extract_channel.py` | Helpers to read the JOINER daily HDF5 files |
| `extract_band.py` | Cuts bands out of the daily Default-mission files onto a 122.07 kHz grid (61 kHz days merged with max). Missing bins stay missing, never a power value |
| `analyse_band.py` | Occupancy per node and band (ITU-R SM.2256 noise estimate + margin): FCO per bin, FBO, busy hour, margin sweep 3-10 dB, data gaps |
| `compare_nodes.py` | Nodes side by side; active bins matched to licences |
| `check_wtr.py` | Ofcom WTR licences within 25 km of each node |
| `licence_vs_use.py` | Licensed vs observed use (Section III-E) |
| `compare_methods.py` | Our method vs the QUB method, bin by bin |
| `run_belfast_code.py` | Runs the QUB stages on our cached data (only the settings their guide allows are changed) |
| `whole_spectrum.py` | Whole-sweep occupancy per 10 MHz block, per hour/day/week |
| `plot_event_weeks.py` | Event-week figures from `whole_spectrum.py` output |
| `fiesta_compare.py` | Fiesta: band occupancy and the 122.475 MHz balloon bin every 15 min; launch windows, event vs normal days. `--exclude-days` for the control weekend |
| `daily_fbo.py` | Daily occupancy before/after the 13 Aug bin-spacing change |
| `mela_check.py` | Mela: UL 2100/1800/800 and Wi-Fi ch 1, Mela-day event hours vs other days and other Sundays |
| `overlap_check.py` | Overlap / consistency check between caches |

## Method (ITU-R SM.2256-2)

- Noise per sweep: linear mean of the quietest 20 % of bins in the band
- Busy bin: power > noise + 5 dB (sensitivity 3-10 dB)
- FCO per bin, FBO = mean over a band; Wi-Fi channel busy if > 50 % of its bins are busy
- Active bin: FCO > 1 %; recording gaps are flagged, not counted as idle
