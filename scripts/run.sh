#!/bin/bash
# DySPAN taxi bands: ITU-R SM.2256 occupancy with our pipeline and Aditya's code on the same data.
# Run from this folder, with the venv active:
#   cd ~/dyspan_itu && source ~/dyspan/venv/bin/activate
#   nohup bash run.sh > log.txt 2>&1 &
# Inputs are READ from ~/dyspan (nothing there is changed). Outputs go to ./results/.
OLD=~/dyspan
CACHE=$OLD/cache_all          # all taxi bands: VHF High/Low base+mobile, PMR446, UHF 425-470 MHz
WTR=$OLD/wtr_check/wtr_near_nodes.csv
MARGIN=5
set -u
mkdir -p results

echo "===== our pipeline ($(date)) ====="
for M in itu80_sweep itu80_time; do
  python code/analyse_band.py --cache $CACHE --method $M --thresh $MARGIN --out results/ours
done
python code/compare_nodes.py --results results/ours --wtr $WTR --duty duty_per_bin_itu80_sweep_thr${MARGIN}dB_daily.csv

echo "===== Aditya's code ($(date)) ====="
python code/run_belfast_code.py --cache $CACHE --belfast-code belfast_code --margin $MARGIN --out results/aditya

echo "===== comparison ($(date)) ====="
python code/compare_methods.py --ours results/ours --belfast results/aditya --margin $MARGIN
echo "===== all done ($(date)) ====="
