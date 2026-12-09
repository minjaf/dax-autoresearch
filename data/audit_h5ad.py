"""Audit sample QC and the count scale of embryonic DAX1 raw/X.

Usage: python audit_h5ad.py INPUT --out summary.json
INPUT is an H5AD or a staged directory with observations.tsv and raw-csr/*.npy.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np


QC_COLUMNS = [
    "mouse", "total_counts", "n_genes_by_counts", "pct_counts_mt",
    "doublet_score", "predicted_doublet",
]


def read_column(group, column):
    node = group[column]
    if isinstance(node, h5py.Dataset):
        if node.dtype.kind in "SO":
            return node.asstr()[:]
        return node[:]
    return node["categories"].asstr()[:][node["codes"][:]]


def load_expression(path):
    """Load only the nonzero values, row pointer, and QC columns."""
    if path.is_dir():
        with (path / "observations.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        obs = {key: np.array([row[key] for row in rows]) for key in QC_COLUMNS}
        obs["predicted_doublet"] = np.char.lower(obs["predicted_doublet"]) == "true"
        csr = path / "raw-csr"
        return obs, np.load(csr / "indptr.npy", mmap_mode="r"), np.load(csr / "data.npy", mmap_mode="r")

    with h5py.File(path, "r") as source:
        raw = source["raw/X"]
        if raw.attrs["encoding-type"] not in ["csr_matrix", b"csr_matrix"]:
            raise ValueError("Expected raw/X in compressed sparse row layout")
        obs = {key: read_column(source["obs"], key) for key in QC_COLUMNS}
        return obs, raw["indptr"][:], raw["data"][:]


def error_summary(residual, row_gap, max_implied_depth_gap):
    return {
        "n_entries": int(residual.size),
        "fraction_within_0.001": float(np.mean(residual < 0.001)),
        "fraction_within_0.01": float(np.mean(residual < 0.01)),
        "p50_p95_p99_max": np.quantile(residual, [.5, .95, .99, 1]).tolist(),
        "row_sums_matching_obs": int(np.sum(row_gap == 0)),
        "sum_rounded_minus_obs_range": [int(row_gap.min()), int(row_gap.max())],
        "max_abs_row_sum_minus_inferred_depth": int(max_implied_depth_gap),
    }


def audit(path):
    obs, ptr, data = load_expression(path)
    for name in ["total_counts", "n_genes_by_counts", "pct_counts_mt", "doublet_score"]:
        obs[name] = np.asarray(obs[name], dtype=np.float64)
    result = {"nonzero_entries": int(data.size), "dtype": str(data.dtype), "animals": {}}
    for mouse in sorted(set(obs["mouse"])):
        rows = np.flatnonzero(obs["mouse"] == mouse)
        recorded_depths = obs["total_counts"][rows]
        qc = {
            "cells": int(rows.size),
            "median_obs_total_counts": float(np.median(recorded_depths)),
            "median_obs_n_genes": float(np.median(obs["n_genes_by_counts"][rows])),
            "median_obs_mt_percent": float(np.median(obs["pct_counts_mt"][rows])),
            "n_obs_mt_percent_gt10": int(np.sum(obs["pct_counts_mt"][rows] > 10)),
            "doublet_score_q95": float(np.quantile(obs["doublet_score"][rows], .95)),
            "predicted_doublet_true": int(np.sum(obs["predicted_doublet"][rows])),
        }
        stored = int((ptr[rows + 1] - ptr[rows]).sum())
        residuals = [np.empty(stored, dtype="float32") for _ in range(2)]
        row_gaps = [np.empty(len(rows), dtype="int64") for _ in range(2)]
        max_implied_depth_gap = [0, 0]
        linear_sums = np.empty(len(rows))
        inferred_depths = np.empty(len(rows), dtype="int64")
        start = 0
        for j, row in enumerate(rows):
            values = np.asarray(data[ptr[row]:ptr[row + 1]], dtype=np.float64)
            linear = np.expm1(values)
            if not linear.size or linear.min() <= 0:
                raise ValueError(f"Empty or nonpositive stored values in row {row}")
            inferred_depths[j] = int(np.rint(10000 / linear.min()))
            linear_sums[j] = linear.sum()
            for mode, depth in enumerate([recorded_depths[j], inferred_depths[j]]):
                estimate = linear * (depth / 10000)
                rounded = np.rint(estimate)
                residuals[mode][start:start + linear.size] = np.abs(estimate - rounded)
                row_sum = int(rounded.sum())
                row_gaps[mode][j] = row_sum - recorded_depths[j]
                max_implied_depth_gap[mode] = max(max_implied_depth_gap[mode], abs(row_sum - inferred_depths[j]))
            start += linear.size
        diff = inferred_depths - recorded_depths
        qc["sum_expm1_min_median_max"] = np.quantile(linear_sums, [0, .5, 1]).tolist()
        qc["inferred_depth_equals_obs"] = int(np.sum(diff == 0))
        qc["inferred_depth_minus_obs_min_max"] = [int(diff.min()), int(diff.max())]
        for i, name in enumerate(["obs_depth", "inferred_retained_depth"]):
            qc[name] = error_summary(residuals[i], row_gaps[i], max_implied_depth_gap[i])
        result["animals"][str(mouse)] = qc
    return result


def check_file(path):
    """Hash the original bytes and make HDF5 read each stored dataset."""
    if not path.is_file():
        raise ValueError("--read-all requires the original H5AD file")
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024**2), b""):
            digest.update(block)
    dataset_count = 0
    with h5py.File(path, "r") as source:
        def read_dataset(name, node):
            nonlocal dataset_count
            if not isinstance(node, h5py.Dataset):
                return
            dataset_count += 1
            if node.ndim == 0:
                node[()]
            elif node.size and node.chunks:
                for section in node.iter_chunks():
                    node[section]
            elif node.size:
                row_bytes = node.dtype.itemsize * int(np.prod(node.shape[1:]))
                step = max(1, (16 * 1024**2) // max(1, row_bytes))
                for start in range(0, node.shape[0], step):
                    node[start:start + step]
        source.visititems(read_dataset)
    return {"size_bytes": path.stat().st_size, "sha256": digest.hexdigest(), "datasets_read": dataset_count}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--read-all", action="store_true", help="Also hash the source file and read every HDF5 dataset")
    args = parser.parse_args()
    result = audit(args.input)
    if args.read_all:
        result["integrity"] = check_file(args.input)
    args.out.write_text(json.dumps(result, indent=2) + "\n")
