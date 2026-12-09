"""Select previously unrepresented, sparse comparison strata from GSE184708."""
import csv
import gzip
import sys
from pathlib import Path

source, out = map(Path, sys.argv[1:])
out.mkdir(exist_ok=True)
with (source / "selected_reference.tsv").open() as handle:
    existing = {r["barcode"] for r in csv.DictReader(handle, delimiter="\t")}
with gzip.open(next(source.glob("*barcodes.tsv.gz")), "rt") as handle:
    index = {b.strip().strip('"'): i+1 for i,b in enumerate(handle)}
wanted = {"Meson. Tubules", "Mesonephric Mesenchyme", "Coelomic Epithelium", "Pre-supp."}
rows = []
with gzip.open(next(source.glob("*meta_data.csv.gz")), "rt") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        barcode, label, stage = row[""], row["Annotation_R"], row["time"]
        if row["sex"] != "XY" or stage not in ("E12.5","E13.5","E16.5") or barcode in existing:
            continue
        if label in wanted or (label == "Invading Meson." and stage == "E16.5"):
            rows.append((index[barcode], barcode, row["orig.ident"], stage, label))
with (out / "selected_reference.tsv").open("w") as handle:
    writer=csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["source_col","barcode","capture","stage","label"])
    writer.writerows(sorted(rows))
print(len(rows), "supplementary cells")
