#!/usr/bin/env python3
"""Calibrate E02 scores on the selected public GSE184708 atlas cells."""
import argparse
import gzip
import importlib.util
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd


def read_tsv(path):
    return pd.read_csv(path, sep="\t")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reference", required=True, type=Path)
    ap.add_argument("--e02", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--supplement", type=Path, help="Optional disjoint rare-cell selection in the same matrix format")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    ref = args.reference
    cells = read_tsv(ref / "selected_reference.tsv")
    genes = pd.read_csv(ref / "reference_genes.tsv", header=None, sep="\t")[0].astype(str).tolist()
    if len(genes) != len(set(genes)):
        raise ValueError("reference_genes.tsv must contain unique symbols")
    required = {"source_col", "barcode", "capture", "stage", "label"}
    if not required.issubset(cells.columns):
        raise ValueError(f"selected_reference.tsv missing {sorted(required - set(cells.columns))}")
    cells["source_col"] = pd.to_numeric(cells["source_col"], errors="raise").astype(int)
    if cells["source_col"].duplicated().any() or cells["barcode"].duplicated().any():
        raise ValueError("Selected source columns and barcodes must be unique")
    if len(cells) != 5867:
        raise ValueError(f"Expected 5867 selected cells; found {len(cells)}")
    if not set(cells["stage"].astype(str)).issubset({"E12.5", "E13.5", "E16.5"}):
        raise ValueError("Unexpected stage in selected_reference.tsv")

    spec = importlib.util.spec_from_file_location("e02_calibration", args.e02)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load E02 module: {args.e02}")
    e02 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(e02)
    marker_union = list(e02.MARKER_UNION)
    excluded = {"Foxl2", "Kcnj1"}
    names = [g for g in marker_union if g not in excluded]
    missing = sorted(set(names) - set(genes))
    if missing:
        raise ValueError(f"Reference lacks E02 marker genes other than excluded pair: {missing}")
    gidx = {g: i for i, g in enumerate(genes)}
    from scipy.sparse import coo_matrix

    def read_selected(folder, selection):
        triplets = np.memmap(folder / "selected.bin", dtype="<u4", mode="r").reshape(-1, 3)
        gene, cell, umi = triplets.T
        if gene.max() >= len(genes) or cell.max() >= len(selection):
            raise ValueError("Triplet is outside the selected matrix")
        mat = coo_matrix((umi, (cell, gene)), shape=(len(selection), len(genes))).tocsr()
        totals = np.asarray(mat.sum(axis=1)).ravel()
        if np.any(totals <= 0):
            raise ValueError("Cell with zero depth")
        return np.log1p(1e4 * mat[:, [gidx[g] for g in names]].toarray() / totals[:, None]), totals

    X, depth = read_selected(ref, cells)
    if args.supplement:
        extra = read_tsv(args.supplement / "selected_reference.tsv")
        if set(extra.barcode) & set(cells.barcode):
            raise ValueError("Duplicate cell in supplementary set")
        extra_x, extra_depth = read_selected(args.supplement, extra)
        X = np.vstack((X, extra_x))
        depth = np.concatenate((depth, extra_depth))
        cells = pd.concat([cells, extra], ignore_index=True)

    # Validate selected barcode/stage/sex against the public author metadata.
    meta_path = ref / "GSE184708_mayere_meta_data.csv.gz"
    with gzip.open(meta_path, "rt", newline="") as f:
        meta = pd.read_csv(f, sep="\t", dtype=str)
    if meta.empty:
        raise ValueError("Empty author metadata")
    id_col = meta.columns[0]
    if meta[id_col].duplicated().any():
        raise ValueError("Author metadata cell IDs are not unique")
    meta = meta.set_index(id_col)
    if not cells["barcode"].astype(str).isin(meta.index).all():
        raise ValueError("Some selected barcodes do not join author metadata")
    joined = meta.loc[cells["barcode"].astype(str)]
    if "Annotation_R" not in joined:
        raise ValueError("Author metadata lacks Annotation_R")
    native = joined["Annotation_R"].astype(str).to_numpy()
    if not (joined["sex"] == "XY").all():
        raise ValueError("Non-XY reference cell")
    if not np.array_equal(joined["time"].to_numpy(), cells.stage.to_numpy()):
        raise ValueError("Author stage disagrees with selection")
    if not np.array_equal(joined["orig.ident"].to_numpy(), cells.capture.to_numpy()):
        raise ValueError("Author capture disagrees with selection")
    source_depth = pd.to_numeric(joined["total_counts"], errors="raise").to_numpy()
    eligible = meta[meta.sex.eq("XY") & meta.time.isin(["E12.5", "E13.5", "E16.5"])]
    scores = e02.make_scores(X, names)
    parent = np.asarray(scores["parent"], dtype=bool)
    clean = {r: np.asarray(scores[r], dtype=bool) & ~np.asarray(scores["incompatible"], dtype=bool)
             for r in ("baseline", "strict", "loose")}
    pax8_idx = names.index("Pax8") if "Pax8" in names else None
    pax8 = X[:, pax8_idx] > 0 if pax8_idx is not None else np.zeros(len(cells), bool)
    counts = scores["count"]
    capture_rows = []
    stage_rows = []
    all_rows = []
    score_flags = {"parent": parent, "pax8": pax8, **clean,
                   "pax8_baseline": pax8 & clean["baseline"],
                   "baseline_before_exclusion": scores["baseline"],
                   "both_panel_counts": (counts["rete"] >= 2) & (counts["sertoli"] >= 2)}
    # Reference labels are used only to audit the previously frozen marker calls.
    for dims, rows in [(["time","orig.ident"], capture_rows), (["time"], stage_rows), ([], all_rows)]:
        strata = eligible.groupby(dims, sort=True) if dims else [((), eligible)]
        for key, source in strata:
            keys = key if isinstance(key, tuple) else (key,)
            group = dict(zip(dims,keys))
            base = np.ones(len(cells), dtype=bool)
            for field, value in group.items():
                base &= joined[field].to_numpy() == value
            for label in sorted(set(source.Annotation_R) | {"Supporting Like (Early + Late)"}):
                native_labels = ["Early Supporting Like","Late Supporting Like"] if label.startswith("Supporting Like (") else [label]
                selected = base & np.isin(native, native_labels)
                n = int(selected.sum())
                available = int(source.Annotation_R.isin(native_labels).sum())
                row = dict(stage=group.get("time","all"),capture=group.get("orig.ident","all"),
                           native_label=label,available_n=available,selected_n=n)
                for name, flags in score_flags.items():
                    v = int(np.sum(flags & selected))
                    row[name+"_n"] = v
                    row[name+"_fraction"] = v/n if n else None
                row["baseline_fraction_parent"] = row["baseline_n"]/row["parent_n"] if row["parent_n"] else None
                row["strict_fraction_parent"] = row["strict_n"]/row["parent_n"] if row["parent_n"] else None
                rows.append(row)
    for filename,rows in [("calibration_by_capture.tsv",capture_rows),("calibration_by_stage.tsv",stage_rows),("calibration_overall.tsv",all_rows)]:
        pd.DataFrame(rows).to_csv(args.out / filename, sep="\t",index=False,na_rep="NA",float_format="%.8g")

    diagnostics = {
        "reference": "Mayere et al. GSE184708; selected E01 public reference",
        "selected_cells": len(cells), "captures": sorted(cells["capture"].astype(str).unique()),
        "stages": dict(Counter(cells["stage"].astype(str))), "native_label_counts": dict(Counter(native)),
        "metadata_joined": True, "xy_verified": True,
        "author_stage_verified": True, "author_capture_verified": True, "selected_vs_source_depth_exact": int(np.sum(depth==source_depth)), "max_abs_depth_difference": int(np.max(np.abs(depth.astype(float)-source_depth))), "depth_source": "all selected.bin triplets",
        "depth_sum": int(depth.sum()), "depth_min": int(depth.min()), "depth_max": int(depth.max()),
        "score_gene_count": len(names), "excluded_gate_genes": sorted(excluded),
        "excluded_gate_genes_present_in_reference": {g: g in gidx for g in excluded},
        "score_genes_missing": missing, "pax8_detected_threshold": "log1p(CP10k) > 0",
        "pax8_gene_available": pax8_idx is not None,
        "parent_n": int(parent.sum()), "clean_gate_n": {r: int(v.sum()) for r, v in clean.items()},
        "pax8_n": int(pax8.sum()), "pax8_clean_baseline_n": int((pax8 & clean["baseline"]).sum()),
        "panel_counts": {p: {"mean": float(np.mean(counts[p])), "max": int(np.max(counts[p]))}
                         for p in ("sertoli", "rete")},
        "limitations": [
            "Atlas cells are an explicit selected subsample; stage summaries are not natural frequencies.",
            "Captures are reported separately and are not independent-animal averaged.",
            "Author-defined Supporting Like strata are comparisons, not histology truth.",
            "This public reference calibration does not estimate clinical sensitivity."
        ]
    }
    with open(args.out / "calibration_diagnostics.json", "w") as f:
        json.dump(diagnostics, f, indent=2, sort_keys=True)


if __name__ == "__main__":
    main()
