#!/usr/bin/env bash
set -eu
g++ -O3 -Wall -std=c++17 extract.cpp -lz -o extract
for stage in E11 E12 E13; do
    for sex in F M; do
        for rep in R1 R2; do
            sample="${stage}-${sex}-${rep}"
            if test -s "$sample.reduced.tsv"; then continue; fi
            ./extract "../GSE288206_$sample" genes.txt > "$sample.partial"
            mv "$sample.partial" "$sample.reduced.tsv"
            echo "$sample done"
        done
    done
done
python3 summarise.py ../atac.tsv
python3 sex_sensitivity.py
python3 enrichment.py
python3 robustness.py
