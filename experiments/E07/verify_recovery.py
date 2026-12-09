#!/usr/bin/env python3
"""Evaluate two existing transfers on prespecified, fit-excluded positive control gates."""
import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

SERTOLI_SECONDARY = ("Dmrt1", "Cyp26b1", "Ptgds")
ERY_PRIMARY = ("Klf1", "Epb42")
ERY_SECONDARY = ("Epb42", "Rhag", "Ermap", "Spta1")
PANELS = {"Sertoli": ("Amh", *SERTOLI_SECONDARY),
          "Blood": tuple(dict.fromkeys((*ERY_PRIMARY, *ERY_SECONDARY)))}
THRESHOLD = 0.80
MIN_CONTROLS = 20

def read_rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write_rows(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def existing_calls(path, n):
    rows = read_rows(path)
    calls = [None] * n
    for row in rows:
        i = int(row["row_index"])
        if i < 0 or i >= n or calls[i] is not None:
            raise ValueError("Out-of-range or duplicated observation index")
        calls[i] = row["lineage"]
    if len(rows) != n or any(not x for x in calls):
        raise ValueError("Missing observation or lineage value")
    return np.array(calls, dtype=object)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", required=True, type=Path, help="Local staged E01 input directory")
    p.add_argument("--unmasked-features", required=True, type=Path)
    p.add_argument("--masked-features", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    data = args.data
    feature_sets = [{r["gene"] for r in read_rows(f)}
                    for f in (args.unmasked_features, args.masked_features)]
    overlap = []
    for lineage, names in PANELS.items():
        for name in names:
            overlap.append({"control": lineage, "gene": name,
                            "selected_unmasked": int(name in feature_sets[0]),
                            "selected_masked": int(name in feature_sets[1])})
    write_rows(args.output / "feature_exclusion.tsv", overlap)
    if any(r["selected_unmasked"] or r["selected_masked"] for r in overlap):
        raise ValueError("One or more prespecified control markers entered a fit")

    obs = read_rows(data / "observations.tsv")
    if len({r["_index"] for r in obs}) != len(obs):
        raise ValueError("Original observation IDs are duplicated")
    design = {r["mouse"]: r["public_mouse"] for r in read_rows(data / "E01_design.tsv")}
    animal = np.array([design[r["mouse"]] for r in obs])
    all_names = [r["_index"] for r in read_rows(data / "raw-var-names.tsv")]
    markers = list(dict.fromkeys(name for panel in PANELS.values() for name in panel))
    if any(all_names.count(g) != 1 for g in markers):
        raise ValueError("Missing or duplicated marker gene")
    root = data / "raw-csr"
    if not (root / "complete").is_file():
        raise ValueError("Incomplete staged CSR")
    arrays = [np.load(root / (k+".npy"), mmap_mode="r") for k in ("data", "indices", "indptr")]
    shape = tuple(json.loads((root / "shape.json").read_text()))
    if shape != (len(obs), len(all_names)):
        raise ValueError("CSR, observation and feature dimensions disagree")
    x = csr_matrix(tuple(arrays), shape=shape, copy=False)
    selected = x[:, [all_names.index(m) for m in markers]].toarray()
    if not np.all(np.isfinite(selected)) or np.any(selected < 0):
        raise ValueError("Invalid matrix value for 0/nonzero detection")
    detected = {m: selected[:, i] > 0 for i,m in enumerate(markers)}
    sertoli = detected["Amh"] & np.logical_or.reduce([detected[g] for g in SERTOLI_SECONDARY])
    erythroid = np.logical_or.reduce([detected[g] & detected[h] for g in ERY_PRIMARY
                                      for h in ERY_SECONDARY if g != h])
    dual = sertoli & erythroid
    gates = {"Sertoli": sertoli & ~dual, "Blood": erythroid & ~dual}
    models = {"unmasked": existing_calls(data / "E01-cell-calls.tsv.gz", len(obs)),
              "globin_masked": existing_calls(data / "E01-no-globin-cell-calls.tsv.gz", len(obs))}
    summary = []
    dual_rows = []
    for mouse in sorted(set(animal)):
        cells = animal == mouse
        dual_rows.append({"mouse":mouse, "observations":int(cells.sum()),
                          "dual_positive_excluded":int((cells & dual).sum())})
        for label, gate in gates.items():
            positive = gate & cells
            n = int(positive.sum())
            for model, predictions in models.items():
                calls = predictions[positive]
                correct = int(np.count_nonzero(calls == label))
                abstained = int(np.count_nonzero(calls == "uncertain"))
                wrong = n - correct - abstained
                status = "insufficient_support" if n < MIN_CONTROLS else (
                    "pass" if correct >= THRESHOLD*n else "fail")
                summary.append({"mouse":mouse, "control":label if label=="Sertoli" else "erythroid",
                                "expected_atlas_label":label, "model":model, "support":n,
                                "correct":correct, "wrong_lineage":wrong, "uncertain":abstained,
                                "recovery":round(correct/n,6) if n else "", "status":status})
    write_rows(args.output / "recovery.tsv", summary)
    write_rows(args.output / "dual_positive.tsv", dual_rows)
    for model in models:
        relevant = [r for r in summary if r["model"] == model]
        status = "pass" if all(r["status"] == "pass" for r in relevant) else (
            "fail" if any(r["status"] == "fail" for r in relevant) else "unresolved")
        print(model, status, "passing strata", sum(r["status"] == "pass" for r in relevant),
              "of", len(relevant))

if __name__=="__main__":
    main()
