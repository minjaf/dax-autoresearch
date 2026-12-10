import gzip, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse

D = Path(sys.argv[1]) / "data"
raw = D / "raw-csr"
shape = tuple(json.loads((raw / "shape.json").read_text()))
X = sparse.csr_matrix(tuple(np.load(raw / f"{k}.npy", mmap_mode="r")
                             for k in ("data", "indices", "indptr")), shape=shape)
obs = pd.read_csv(D / "observations.tsv", sep="\t", usecols=["_index", "mouse"])
genes = pd.read_csv(D / "raw-var-names.tsv", sep="\t", header=0,
                    keep_default_na=False).iloc[:, 0].astype(str)
assert X.shape[0] == len(obs) and len(genes) == X.shape[1]
assert obs["_index"].is_unique and obs.mouse.notna().all() and genes.is_unique
markers = ["Amh", "Dmrt1", "Cyp26b1", "Ptgds", "Klf1", "Epb42",
           "Rhag", "Ermap", "Spta1"]
gi = {g: i for i, g in enumerate(genes)}
missing = [g for g in markers if g not in gi]
assert not missing, f"Missing marker genes: {missing}"
det = {g: np.asarray(X[:, gi[g]].toarray()).ravel() > 0 for g in markers}
sertoli = det["Amh"] & (det["Dmrt1"] | det["Cyp26b1"] | det["Ptgds"])
erythroid = (det["Klf1"] | det["Epb42"]) & (
    (det["Epb42"] & (det["Klf1"] | det["Rhag"] | det["Ermap"] | det["Spta1"])) |
    (det["Rhag"] | det["Ermap"] | det["Spta1"]))
dual = sertoli & erythroid
controls = {"Sertoli": sertoli & ~dual, "Erythroid proxy": erythroid & ~dual}
design = pd.read_csv(D / "E01_design.tsv", sep="\t", dtype=str)
assert design.mouse.is_unique
mouse_names = dict(zip(design.mouse, design.public_mouse))
models = {
    "pre-mask": D / "E01-cell-calls.tsv.gz",
    "post-mask": D / "E01-no-globin-cell-calls.tsv.gz",
}
results = []
for model, path in models.items():
    calls = pd.read_csv(path, sep="\t", usecols=["row_index", "lineage"])
    assert calls.row_index.is_unique and len(calls) == len(obs)
    assert np.array_equal(calls.row_index.to_numpy(), np.arange(len(obs)))
    labels = calls.lineage.to_numpy()
    for mouse in obs.mouse.unique():
        m = obs.mouse.eq(mouse).to_numpy()
        for cls, gate in controls.items():
            ix = np.flatnonzero(m & gate)
            assigned = labels[ix]
            correct_label = "Sertoli" if cls == "Sertoli" else "Blood"
            abstain = np.isin(assigned, ["uncertain", "unassigned", ""])
            num, den = int((assigned == correct_label).sum()), len(ix)
            results.append({
                "mouse": mouse_names.get(mouse, mouse), "class": cls, "model": model,
                "numerator": num, "denominator": den, "abstentions": int(abstain.sum()),
                "accuracy": num / den if den else None,
                "passes": bool(den >= 20 and num / den >= 0.8) if den else False,
            })
feature_checks = {}
for key, path in {
    "pre-mask": D.parent / "experiments/E01-atlas/results/selected_features.tsv",
    "post-mask": D.parent / "experiments/E01-atlas/no-globin/selected_features.tsv",
}.items():
    if path.exists():
        f = pd.read_csv(path, sep="\t")
        feature_checks[key] = {g: bool((f.gene == g).any()) for g in markers}
post = [r for r in results if r["model"] == "post-mask"]
print(json.dumps({
    "threshold": 0.8, "minimum_per_mouse_class": 20,
    "terminal_question_passes": len(post) == 8 and all(r["passes"] for r in post),
    "dual_positive_by_mouse": {
        mouse_names.get(m, m): int((dual & obs.mouse.eq(m).to_numpy()).sum())
        for m in obs.mouse.unique()
    },
    "results": results, "marker_fit_membership": feature_checks,
}, allow_nan=False))
