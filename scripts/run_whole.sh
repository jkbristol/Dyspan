#!/bin/bash
# Whole-sweep event-week analysis: 4 nodes in parallel, both weeks, then figures.
cd ~/dyspan_itu && source ~/dyspan/venv/bin/activate
mkdir -p logs results/whole/cache
for n in Belfast-Computer-Science-Building Bristol-M-Shed Bristol-Bristol-Digital-Futures-Institute Bristol-HH-Wills-Physics-Laboratory; do
  ( python code/whole_spectrum.py extract --nodes $n --start 2026-08-04 --end 2026-08-10 --out results/whole/cache
    python code/whole_spectrum.py extract --nodes $n --start 2026-08-24 --end 2026-08-30 --out results/whole/cache
  ) > logs/whole_$n.txt 2>&1 &
done
wait
python code/plot_event_weeks.py --cache results/whole/cache --out results/whole > logs/whole_plots.txt 2>&1
echo "WHOLE DONE" >> logs/whole_plots.txt
