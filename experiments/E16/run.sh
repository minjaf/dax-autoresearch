#!/usr/bin/env bash
# Start in a private E09 analysis folder. Copy E16 source files here alongside the E09 scripts.
# Usage: bash run.sh p2000k original_deg.tsv   or   bash run.sh full original_deg.tsv
set -euo pipefail
root=${1:?Specify the E09 output folder}
original=${2:?Specify a private table of the 77 slide entries}
base=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25
gtf=gencode.vM25.annotation.gtf.gz
dna=GRCm38.primary_assembly.genome.fa.gz
for file in "$gtf" "$dna"; do
    if [[ ! -f "$file" ]]; then
        curl -fsSL --retry 3 -o "$file" "$base/$file"
    fi
    gzip -t "$file"
done
printf '%s  %s\n' 3bc591be24b77f710b6ba5d41022fc5a "$dna" | md5sum --check -
python seeds.py "$gtf" M25.fa Nr0b1 Gk Gk2 Gykl1 Gk5 > candidates.tsv
g++ -O3 -std=c++17 -Wall -Wextra unique.cpp -lz -o unique
./unique build candidates.tsv features.tsv M25.fa "$dna" > unique.tsv
python scan.py "$root"
python read_check.py "$root"
python matches.py "$root" "$original"
python mixing.py "$root"
