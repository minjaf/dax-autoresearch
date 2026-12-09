"""Check the normalized H5AD raw/X values for the three locus/lineage markers."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix


def cell_check(source, output):
    arrays = source / "raw-csr"
    if not (arrays / "complete").is_file():
        raise RuntimeError("Staged CSR is incomplete")
    matrix = csr_matrix(
        tuple(np.load(arrays / f"{name}.npy", mmap_mode="r")
              for name in ("data", "indices", "indptr")),
        shape=tuple(json.loads((arrays / "shape.json").read_text())),
        copy=False,
    )
    obs = pd.read_csv(source / "observations.tsv", sep="\t", dtype={"mouse": str})
    symbols = pd.read_csv(source / "raw-var-names.tsv", sep="\t", keep_default_na=False).iloc[:, 0]
    assert matrix.shape == (len(obs), len(symbols))
    assert obs.iloc[:, 0].is_unique and symbols.is_unique
    mouse_ids = ("1A5", "2C3", "1B4", "2B6")
    assert set(obs["mouse"]) == set(mouse_ids)
    aliases = {"Nr0b1": ("Nr0b1", "Dax1", "Ahch"), "Gk": ("Gk", "Gyk", "D930012N15Rik"), "Sox9": ("Sox9",)}
    observed = {}
    for gene, options in aliases.items():
        hits = list(symbols[symbols.isin(options)].index)
        if len(hits) > 1:
            raise ValueError(f"Multiple matching features for {gene}: {hits}")
        if hits:
            observed[gene] = hits[0]
    selected = matrix[:, list(observed.values())].toarray().astype(np.float64)
    if not np.isfinite(selected).all() or np.any(selected < 0):
        raise ValueError("Unexpected selected-gene scale")
    manual = obs["celltype_manual"].str.casefold()
    scopes = {"whole gonad": np.ones(len(obs), dtype=bool)}
    for label in ("sertoli cells", "early sertoli cells"):
        if not (manual == label).any():
            raise ValueError(f"Expected manual state missing: {label}")
        scopes["manual / " + label] = (manual == label).to_numpy()
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["scope", "mouse", "genotype", "gene", "matched_feature", "cells",
                         "detected_cells", "detection_fraction", "all_cell_mean_expm1", "status"])
        for scope, scope_mask in scopes.items():
            for mouse in mouse_ids:
                keep = scope_mask & obs["mouse"].eq(mouse).to_numpy()
                n = int(keep.sum())
                genotype = "deletion" if mouse in mouse_ids[:2] else "wild_type"
                for gene in aliases:
                    fields = [scope, mouse, genotype, gene]
                    if gene not in observed or n == 0:
                        writer.writerow(fields + ["", n, "", "", "",
                                                  "absent feature" if gene not in observed else "absent group"])
                        continue
                    v = selected[keep, list(observed).index(gene)]
                    count = int(np.count_nonzero(v > 0))
                    writer.writerow(fields + [symbols.iat[observed[gene]], n, count,
                                              f"{count/n:.9g}", f"{np.expm1(v).mean():.9g}",
                                              "measured zero" if count == 0 else "measured"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Directory with staged CSR and two annotation TSVs")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    cell_check(args.source, args.output)
