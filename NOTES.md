# Project notes (what we did and where it is in the paper)

Paper: Overleaf project `DySPAN-2027`. EDAS #1571389618. Last updated 8 Dec 2026.

## Ground rules

- Default-mission data only. Exact results only: no estimated or read-off-a-plot numbers.
- Nodes are compared within the same week only (bin spacing changed on 13 Aug, 61 -> 122 kHz).
- Mela section (III-C) is the QUB team's analysis (Aditya Pawar), 4 dB margin. Rest of the paper is 5 dB.

## Nodes

Four rooftop nodes, same kit: CRFS RFeye receiver, Steatite QMS-00427 omni (10 MHz-1 GHz) + a second antenna above 1 GHz.
Bristol: M Shed, BDFI, HH Wills. Belfast: Computer Science Building (Ashby).

## Paper section -> script -> result

| Paper | Script | Key result |
|---|---|---|
| Table II, Fig 2 (weekly / daily whole-sweep occupancy) | `whole_spectrum.py`, `run_whole.sh` | Belfast 4.55 / 4.80 %, M Shed 5.98 / 5.91 %, BDFI 5.48 / 5.40 %, HH Wills 5.36 / 5.45 % (Fiesta week / Mela week) |
| Fig 3 (occupancy per 100 MHz, Mela week), Fig 4 (CDF) | `whole_spectrum.py` output, fig numbers script | CDF medians -107 to -93 dBm; 3-10 % of bins above -80 dBm |
| III-B Fiesta, Figs 5-6 | `fiesta_compare.py`, `run_fiesta.sh` | Balloon bin busy 1.48 % of launch-window time on Fiesta days vs 0.02 % normal (M Shed). Belfast control = 0 at all times |
| III-C Mela, Table + 3 figures | QUB code (Aditya) | UL 2100: 8.50 -> 28.76 -> 10.09 % (before / 12:00-18:00 / after), 4 dB margin |
| III-D taxi, III-E licences, Fig 9 | `analyse_band.py`, `compare_nodes.py`, `licence_vs_use.py`, `check_wtr.py` | Belfast uses 60 % of licensed VHF taxi base bins, Bristol 37 % |
| III-F Wi-Fi | `analyse_band.py` (wifi24) | Belfast 21.0 % vs busiest Bristol node 10.5 % |
| III-G robustness | `analyse_band.py` margin sweep | Margin 3-10 dB |

## Review checks (8 Dec, `review_checks.sh`)

1. Control weekend 14-16 Aug (real Fiesta days 7-9 Aug removed): M Shed balloon bin in launch windows 0.000 % vs 0.025 % normal days. No weekend effect. **Not yet in paper.**
2. Bin-spacing change on 13 Aug, daily FBO before -> after:
   - UHF PMR rose at all nodes: Belfast 7.9 -> 9.2, BDFI 4.3 -> 4.6, HH Wills 12.9 -> 15.1, M Shed 9.3 -> 10.1 %
   - VHF High base: Belfast 5.8 -> 4.0, BDFI 0.16 -> 0.08, HH Wills 2.0 -> 1.6, M Shed 21.6 -> 35.4 % (only 5-7 days before)
   - **Not yet in paper.**
3. Fig 5 numbers re-checked: match.

## Distances (checked 8 Dec)

- Ashton Court launch arena -> M Shed ~2.9 km, -> BDFI ~4.4 km (assumes BDFI node at 65 Avon Street)
- Botanic Gardens event area -> Belfast node ~0.4 km

## Open items

- Mela recompute at 5 dB (`run_mela.sh`) not run yet. QUB 4 dB value for 1950-1960 MHz outside the event (27.3 %) does not match Fig 3 (~1.6 % for 1900-2000 MHz).
- Redraw QUB's 3 Mela figures in pgfplots for a consistent style (need their CSVs).
- Add the two review-check sentences (III-B, III-G).
- Fig 5 caption: mention the BDFI 04:00-06:00 activity on normal days; use "bin containing 122.475 MHz".
- Missing node details: second antenna model, RFeye model, mounting height.
- Submission: EDAS closed 7 Dec; late-upload request to j.le@comsoc.org (8 Dec).
- Not in repo: the fig-numbers script used for Figs 3-4 (not in the local copy).

## Journal version: to do (from reviews, 18 Dec 2026)
- Full 61 -> 122 kHz re-binning (linear mean) of Fiesta and Business Radio data (`scripts/run_rebin.sh fiesta`, running on server); compare with the same-spacing baseline in the paper (1.479 % vs 0.011 %).
- Confidence intervals / block-bootstrap uncertainty, matched weekday/weekend comparisons, coverage for every event and baseline window.
- Mela: one noise-reference method for the whole paper (per band vs Aditya's 100 MHz intervals); compare with all other Sundays (our 5 dB run: 2100 UL 13.0 % vs 5.4 %); define Before/After windows; coverage of 23 Aug baseline; remove flat WLAN 6 ch29 trace.
- Path-loss filter for licence matching (WTR location, antenna height, power vs node detection threshold).
- Receiver details: noise figure, cable loss, attenuation values; justify 3 MHz running median.
- Restore figures cut for the 8-page limit (CDF of received power, licence bars, Fiesta band bars, taxi bars, Wi-Fi by day, Mela Sunday map/bars), BDFI spectrogram (19-20 Aug noise-floor rise).
- Code/data availability statement; sensitivity of the 1 % active-bin rule; one-node-per-city licence comparison.
