#!/bin/bash
# Extra Fiesta bands, 4-20 Aug, all four nodes, one pass per daily file (reading the file is the slow part).
# Runs next to the airband job; nothing already running is changed.
#   cd ~/dyspan_itu && source ~/dyspan/venv/bin/activate && bash extract_fiesta_more.sh
NODES="Belfast-Computer-Science-Building Bristol-M-Shed Bristol-Bristol-Digital-Futures-Institute Bristol-HH-Wills-Physics-Laboratory"
BANDS="vhf_high_base vhf_high_mob vhf_low_base vhf_low_mob pmr446 uhf_pmr wifi24 cell_ul_800 cell_ul_900 cell_ul_1800 cell_ul_2100 cell_ul_2600"
mkdir -p logs
nohup bash -c "for n in $NODES; do python code/extract_band.py --nodes \$n --start 2026-08-04 --end 2026-08-20 --bands $BANDS --target_khz 122.07 --out cache_fiesta_aug; done; echo FIESTA MORE DONE" > logs/extract_fiesta_more.txt 2>&1 &
echo "started: tail -n 3 logs/extract_fiesta_more.txt"
