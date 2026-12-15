#!/usr/bin/env bash
# Run in a private analysis folder that also contains the Kallisto 0.51.1 executable.
set -euo pipefail
url=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.transcripts.fa.gz
if [[ ! -f M25.fa.gz ]]; then
    curl -fsSL --retry 3 "$url" -o M25.fa.gz
fi
printf '%s\n' 'a821c0dde39c48b9d2c4b48d36b0180c  M25.fa.gz' | md5sum --check -
gzip -t M25.fa.gz
gzip -dc M25.fa.gz | awk -F'|' '/^>/{print substr($1,2)"\t"$2"\t"$6"\t"$8}' > features.tsv
gzip -dc M25.fa.gz | awk -F'|' '/^>/{print $1;next}{print}' > M25.fa
./kallisto/kallisto index -t 8 -i M25.idx M25.fa
