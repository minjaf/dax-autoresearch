#!/bin/bash
# Run inside private working directory, with E16 unique.cpp in the E09 folder.
set -euo pipefail
B=${1:?E09 working directory}
PY=${2:-python}
dna=$B/GRCm38.primary_assembly.genome.fa.gz
# J must occur zero times in genome, other classes exactly once.
# I, L, R and flank markers must be absent in the annotated transcriptome.
sed -e 's/s.kind=="E"?1:0/s.kind!="J"?1:0/' \
    -e 's/if (gene!=s->gene/if ((s->kind!="E" \&\& s->kind!="J") || gene!=s->gene/' \
    "$B/unique.cpp" > screen.cpp
grep -q 's.kind!="J"?1:0' screen.cpp
grep -q 's->kind!="J"' screen.cpp
g++ -O3 -std=c++17 screen.cpp -lz -o screen
"$PY" seeds24.py "$dna" > seeds24.tsv
./screen build seeds24.tsv "$B/features.tsv" "$B/M25.fa" "$dna" > passing.tmp
mv passing.tmp passing.tsv
