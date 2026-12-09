#!/usr/bin/env bash
# Run after preparing the public E01 reference. Accepts only public input data.
set -euo pipefail
ref=${1:?Usage: bash run.sh REF E02_PY WORK OUT}
e02=${2:?Pass the path to E02 e02.py}
work=${3:?Pass a working directory for extra public atlas strata}
out=${4:?Pass the results directory}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$work" "$out"
python "$here/add_rare.py" "$ref" "$work"
gzip -dc "$ref/GSE184708_raw_counts_gonad_all_samples_XX_XY_E10_to_E16.mtx.gz" \
    | "$ref/filter_matrix" "$work/selected_reference.tsv" > "$work/selected.partial"
mv "$work/selected.partial" "$work/selected.bin"
python "$here/calibrate.py" --reference "$ref" --e02 "$e02" --supplement "$work" --out "$out"
