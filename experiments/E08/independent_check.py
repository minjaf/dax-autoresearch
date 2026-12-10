import json, sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

root = Path(sys.argv[1])
d = root / "data"
c = d / "raw-csr"
with (c / "shape.json").open() as f:
    shape = tuple(json.load(f))
X = csr_matrix(tuple(np.load(c / n, mmap_mode="r") for n in
                     ("data.npy", "indices.npy", "indptr.npy")), shape=shape)
obs = pd.read_csv(d / "observations.tsv", sep="\t")
genes = pd.read_csv(d / "raw-var-names.tsv", sep="\t").iloc[:, 0].astype(str).to_numpy()
if len(obs) != X.shape[0] or len(genes) != X.shape[1] or not obs.iloc[:,0].is_unique or pd.Index(genes).duplicated().any():
    raise ValueError("Row/gene alignment or uniqueness check failed")
mice = ["1A5", "2C3", "1B4", "2B6"]
if set(obs["mouse"].dropna().unique()) != set(mice):
    raise ValueError("Unexpected mouse IDs")
if not {"total_counts", "celltype_manual", "celltype_custom_majority_voting"} <= set(obs.columns):
    raise ValueError("Required observation columns missing")

lower = [g.lower() for g in genes]
globin = np.flatnonzero(np.array([g == "hba" or g == "hbb" or g.startswith("hba-") or g.startswith("hbb-") for g in lower]))
markers = ["Amh", "Dhh", "Dmrt1", "Cldn11"]
marker_idx = [int(np.flatnonzero(genes == g)[0]) for g in markers if np.sum(genes == g) == 1]
if len(marker_idx) != 4 or len(globin) == 0:
    raise ValueError("No uniquely aligned maturation markers found")
if not np.isfinite(X.data).all():
    raise ValueError("Non-finite normalized expression")

# Sparse row blocks avoid densifying the full atlas.
n = X.shape[0]
glob_fraction = np.empty(n)
score = np.empty(n)
total = np.empty(n)
for start in range(0, n, 128):
    stop = min(start + 128, n)
    block = X[start:stop].toarray().astype(np.float64)
    mol = np.expm1(block)
    total[start:stop] = mol.sum(axis=1)
    glob_fraction[start:stop] = mol[:, globin].sum(axis=1) / np.maximum(total[start:stop], 1e-300)
    score[start:stop] = block[:, marker_idx].mean(axis=1)

out = {
    "mice": {m: {"genotype": "deletion" if m in ("1A5", "2C3") else "control"} for m in mice},
    "features": {"n_rows": int(n), "n_genes": int(len(genes)), "available_maturation_markers": [markers[i] for i, g in enumerate(markers) if np.sum(genes == g) == 1],
                 "all_feature_molecule_total_range": [float(total.min()), float(total.max())]},
    "cohorts": {}
}
sets = [
    ("manual_sertoli", "celltype_manual", "sertoli cells"),
    ("manual_early_sertoli", "celltype_manual", "early sertoli cells"),
    ("custom_sertoli", "celltype_custom_majority_voting", "Sertoli cell"),
]
mouse = obs["mouse"].astype(str).to_numpy()
for name, col, label in sets:
    mask = obs[col].astype(str).to_numpy() == label
    counts = {m: int(np.sum(mask & (mouse == m))) for m in mice}
    kept = mask & (glob_fraction <= 0.05)
    kept_counts = {m: int(np.sum(kept & (mouse == m))) for m in mice}
    # Animal-equal weighted medians: each mouse contributes total weight 1/4.
    thresholds = []
    for vals in (score, pd.to_numeric(obs["total_counts"], errors="coerce").to_numpy(float)):
        pairs = []
        for m in mice:
            ix = np.flatnonzero(mask & (mouse == m) & np.isfinite(vals))
            pairs.extend((float(v), 1 / (4 * len(ix))) for v in vals[ix] if len(ix))
        pairs.sort(key=lambda z: z[0])
        cum, threshold = 0.0, None
        for v, w in pairs:
            cum += w
            if cum >= 0.5:
                threshold = v
                break
        thresholds.append(threshold)
    depth = pd.to_numeric(obs["total_counts"], errors="coerce").to_numpy(float)
    strata = (score > thresholds[0]).astype(int) * 2 + (depth > thresholds[1]).astype(int)
    by_mouse = {}
    for m in mice:
        ix = mask & (mouse == m)
        deep = ix & (depth > thresholds[1])
        by_mouse[m] = {
            "all_cells": counts[m], "globin_retained_cells": kept_counts[m],
            "globin_fraction_min": float(glob_fraction[ix].min()) if ix.any() else None,
            "globin_fraction_max": float(glob_fraction[ix].max()) if ix.any() else None,
            "deep_control_globin_fraction_min_max": (
                [float(glob_fraction[deep].min()), float(glob_fraction[deep].max())] if deep.any() else None
            ),
            "strata_all": [int(np.sum(ix & (strata == s))) for s in range(4)],
            "strata_retained": [int(np.sum(kept & (mouse == m) & (strata == s))) for s in range(4)],
        }
    shared_all = [s for s in range(4) if all(by_mouse[m]["strata_all"][s] >= 5 for m in mice)]
    shared_retained = [s for s in range(4) if all(by_mouse[m]["strata_retained"][s] >= 5 for m in mice)]
    shared_both = sorted(set(shared_all) & set(shared_retained))
    out["cohorts"][name] = {
        "label": label, "counts_by_mouse": by_mouse,
        "thresholds": {"maturation_score": thresholds[0], "total_counts": thresholds[1]},
        "strata_with_at_least_5_per_mouse": {"all": shared_all, "globin_retained": shared_retained, "shared_both": shared_both},
        "four_animal_primary_effect_identifiable": (
            len(shared_both) >= 2 and all(kept_counts[m] > 0 and (k := sum(by_mouse[m]["strata_retained"][s] for s in shared_both)) >= 20 and k / kept_counts[m] >= 0.5 for m in mice)
        )
    }
print(json.dumps(out, allow_nan=False, separators=(",", ":")))
