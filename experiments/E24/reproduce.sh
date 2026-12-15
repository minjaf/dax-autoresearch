#!/usr/bin/env bash
# Copy E24 scripts to a private analysis directory first.
set -euo pipefail
B=${1:?E09 directory with E16 unique.cpp, reference genome, and completed 2M run}
G=${2:?M25 GTF file}
A=${3:?E15 atlas_counts.tsv}
D=${4:-prefix}
PY=${PYTHON:-python3}
"$PY" prepare.py "$G" "$B"/p2000k/gene_tpm.tsv "$A"
bash build.sh "$B" "$PY"
g++ -O3 -std=c++17 count.cpp -lz -o count
"$PY" test.py
"$PY" markers.py
"$PY" scan.py "$B" "$D" 3
"$PY" summarize.py "$D"
