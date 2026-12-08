#!/bin/bash
# Extract the two new bands from the raw Default-mission files (slow: reads each daily file).
# Two jobs in parallel, each going through the four nodes one after another.
#   cd ~/dyspan_itu && source ~/dyspan/venv/bin/activate && bash extract_new.sh
NODES="Belfast-Computer-Science-Building Bristol-M-Shed Bristol-Bristol-Digital-Futures-Institute Bristol-HH-Wills-Physics-Laboratory"
mkdir -p logs
# 1. Wi-Fi 2.4 GHz, same period as Aditya's Belfast Wi-Fi analysis, on his 488 kHz grid
nohup bash -c "for n in $NODES; do python code/extract_band.py --nodes \$n --start 2026-09-23 --end 2026-10-06 --bands wifi24 --target_khz 488.28 --out cache_wifi_sep; done; echo WIFI DONE" > logs/extract_wifi.txt 2>&1 &
# 2. Airband around the Balloon Fiesta (normal days before and after), on the 122 kHz grid
nohup bash -c "for n in $NODES; do python code/extract_band.py --nodes \$n --start 2026-08-04 --end 2026-08-20 --bands airband --target_khz 122.07 --out cache_airband_aug; done; echo AIRBAND DONE" > logs/extract_airband.txt 2>&1 &
echo "started: tail -n 3 logs/extract_wifi.txt logs/extract_airband.txt"
