#!/bin/bash
# Belfast Mela with our method (5 dB): extract 4 bands for 23 Aug - 6 Sep, then compare.
cd ~/dyspan_itu && source ~/dyspan/venv/bin/activate && mkdir -p logs results cache_mela
python code/extract_band.py --nodes Belfast-Computer-Science-Building --start 2026-08-23 --end 2026-09-06 \
   --bands cell_ul_2100 cell_ul_1800 cell_ul_800 wifi24 --target_khz 122.07 --out cache_mela
python code/mela_check.py --cache cache_mela --margin 5 > results/mela_5dB.txt 2>&1
python code/mela_check.py --cache cache_mela --margin 4 > results/mela_4dB.txt 2>&1
echo "MELA DONE"
