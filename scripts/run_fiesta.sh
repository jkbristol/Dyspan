#!/bin/bash
# Balloon Fiesta comparison with Aditya's ITU method, after both Fiesta extractions have finished.
#   cd ~/dyspan_itu && source ~/dyspan/venv/bin/activate && nohup bash run_fiesta.sh > logs/fiesta.txt 2>&1 &
python code/fiesta_compare.py --cache cache_airband_aug cache_fiesta_aug \
  --event-days 2026-08-07 2026-08-08 2026-08-09 --windows 05-08,17-20 --margin 5 --focus 122.48 --out results/fiesta
echo "===== FIESTA DONE ====="
