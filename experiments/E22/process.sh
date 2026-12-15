#!/usr/bin/env bash
set -eu
g++ -O3 -std=c++17 extract.cpp -lz -o extract
for mode in filter_matrix raw_matrix; do
    for sample in "$@"; do
        d="$sample/$mode"
        if test -s "$d/selected.tsv"; then continue; fi
        if ! test -s "$d/matrix.mtx.gz"; then echo "waiting for $d"; continue; fi
        ./extract "$d" genes.txt > "$d/selected.tmp"
        mv "$d/selected.tmp" "$d/selected.tsv"
        echo "$d done"
    done
done
