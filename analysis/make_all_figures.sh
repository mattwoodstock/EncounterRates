#!/usr/bin/env bash
# Rebuild every figure (600 dpi PNG, LZW TIFF in figures/tiff, vector PDF in figures/pdf),
# the statistics and the manuscript tables from the simulation results in results/.
#   bash analysis/make_all_figures.sh [/path/to/FoRAGE_V6_..._sources_and_meta.csv]
set -euo pipefail
cd "$(dirname "$0")/.."
[ -f results/realism_gut.csv ] && python3 analysis/splice_satiation.py || true
python3 analysis/theory.py
python3 analysis/trait_screen.py
python3 analysis/depletion.py
[ -f results/switching.csv ] && python3 analysis/switching.py || true
[ -f results/replicates.csv ] && python3 analysis/replicates.py || true
python3 analysis/stats.py
python3 analysis/make_tables.py
python3 analysis/fig1_concept.py
python3 analysis/make_figures.py
python3 analysis/main_figures.py
[ -f results/fish_gut.csv ] && python3 analysis/fish_gut.py || true
if [ $# -ge 1 ]; then python3 analysis/patterns.py "$1"; else python3 analysis/patterns.py; fi
if [ $# -ge 1 ]; then python3 analysis/forage_diagnostic.py "$1"; fi
