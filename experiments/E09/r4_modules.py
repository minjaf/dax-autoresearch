"""Adult expression QC and module contrasts. Each sample is one animal within a tissue."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from quantify import SAMPLES

MODULES = {
    "caput": ["Crisp1", "Gpx5"],
    "acidification": ["Foxi1", "Atp6v1b1", "Atp6v0a4"],
    "spermiogenesis": ["Tnp1", "Prm1"],
    "flagellar": ["Akap4", "Odf2"],
    "Sertoli": ["Sox9", "Amh", "Dhh", "Fshr", "Wt1", "Cldn11"],
    "Leydig": ["Insl3", "Hsd3b1", "Hsd17b3", "Cyp17a1", "Lhcgr"],
    "adrenal": ["Star", "Cyp11a1", "Hsd3b1", "Cyp21a1", "Cyp11b1"],
}


def qc(root, x):
    # PCA on centered log2(TPM+1), samples as observations.
    arr = x.to_numpy(dtype=float, copy=True).T
    arr -= arr.mean(axis=0, keepdims=True)
    u, singular, _ = np.linalg.svd(arr, full_matrices=False)
    explained = singular**2 / (singular**2).sum()
    pcs = pd.DataFrame(u[:, :3] * singular[:3], index=x.columns, columns=["PC1", "PC2", "PC3"])
    pcs["tissue"] = [s.split("_")[1] for s in x.columns]
    for i,s in enumerate(x.columns):
        distance = {t: np.linalg.norm(arr[i] - arr[(pcs.tissue == t) & (pcs.index != s)].mean(0))
                    for t in pcs.tissue.unique()}
        pcs.loc[s, "nearest"] = min(distance, key=distance.get)
    print("Closest held-out centroid matches:", (pcs.nearest == pcs.tissue).sum())
    print("PC1–3 explained:", explained[:3].round(4))
    pcs.to_csv(root / "sample_pcs.tsv", sep="\t", index_label="sample")
    pd.DataFrame({"variance_fraction": explained}).to_csv(root / "pca_variance.tsv", sep="\t", index=False)


def contrast(x):
    centered = x.sub(x.mean(axis=1), axis=0)
    scores = centered.median(axis=0)
    group = scores.index.str.startswith("d")
    return scores[group].mean() - scores[~group].mean()


def main(root):
    tpm = pd.read_csv(root / "gene_tpm.tsv", sep="\t", keep_default_na=False)
    assert tpm.gene.is_unique and set(tpm.columns)==set(SAMPLES+["gene","name"])
    log_expr = np.log2(tpm[SAMPLES] + 1)
    qc(root, log_expr)
    log_expr.index = tpm.name
    unique = log_expr.loc[~log_expr.index.duplicated(keep=False)]
    for marker in ("Gpx5", "Prm1", "Cyp21a1"):
        print("Highest", marker, unique.loc[marker].idxmax())
    summary=[]
    for tissue in ("ep","t","ad","ad_excluding_degraded"):
        samples = [s for s in SAMPLES if s.endswith("_"+tissue.split("_")[0])
                   and not (tissue=="ad_excluding_degraded" and s=="c5_ad")]
        for label,genes in MODULES.items():
            missing = set(genes)-set(unique.index)
            if missing:
                raise ValueError(f"Ambiguous or missing {label} genes {missing}")
            x = unique.loc[genes,samples]
            # Recenter on every omission and recompute the between-group contrast.
            loo = [contrast(x.drop(columns=s)) for s in samples]
            summary.append(dict(tissue=tissue, module=label, delta=contrast(x),
                                loo_min=min(loo), loo_max=max(loo)))
    out=pd.DataFrame(summary)
    out.to_csv(root / "module_summary.tsv", sep="\t", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
