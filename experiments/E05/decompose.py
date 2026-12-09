"""Decompose captured-cell mean expression into composition and within-state terms."""
import argparse
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix


DELETION = ("1A5", "2C3")
CONTROL = ("1B4", "2B6")
GENES = ("Nr0b1", "Sox9")


def main(data, output, atlas):
    output.mkdir(parents=True, exist_ok=True)
    raw = data / "raw-csr"
    if not (raw / "complete").is_file():
        raise RuntimeError("The staged expression matrix is incomplete.")
    matrix = csr_matrix(
        tuple(np.load(raw / f"{name}.npy", mmap_mode="r") for name in ("data", "indices", "indptr")),
        shape=tuple(json.loads((raw / "shape.json").read_text())), copy=False,
    )
    obs = pd.read_csv(data / "observations.tsv", sep="\t", keep_default_na=False)
    genes = pd.read_csv(data / "raw-var-names.tsv", sep="\t", keep_default_na=False).iloc[:, 0]
    assert matrix.shape == (len(obs), len(genes)) and obs.iloc[:, 0].is_unique and genes.is_unique
    assert set(obs.mouse) == set(DELETION + CONTROL)
    indices = [int(np.flatnonzero(genes == gene).item()) for gene in GENES]
    values = np.expm1(matrix[:, indices].toarray().astype(np.float64))
    assert (values >= 0).all() and np.isfinite(values).all()
    for i, gene in enumerate(GENES):
        obs[gene] = values[:, i]
    schemes = {"manual": "celltype_manual", "custom": "celltype_custom_majority_voting"}
    if atlas is not None:
        calls = pd.read_csv(atlas, sep="\t", keep_default_na=False)
        if len(calls) != len(obs) or not np.array_equal(calls.row_index.values, np.arange(len(obs))):
            raise ValueError("Atlas calls must use every native CSR row in verified order.")
        obs["atlas"] = calls.lineage.to_numpy()
        schemes["atlas"] = "atlas"
    population = obs.groupby("mouse")[list(GENES)].mean()
    totals = obs.mouse.value_counts()
    component_rows, pair_rows = [], []
    for annotation, label in schemes.items():
        work = obs.assign(state=obs[label].replace({"": "<missing annotation>"}))
        grouped = work.groupby(["mouse", "state"], sort=True)
        sizes = grouped.size().unstack()
        means = {gene: grouped[gene].mean().unstack() for gene in GENES}
        for gene, mutant, control in itertools.product(GENES, DELETION, CONTROL):
            composition = within = unmatched = 0.
            n_shared = n_only_d = n_only_c = 0
            for state in sizes.columns:
                nd, nc = sizes.at[mutant, state], sizes.at[control, state]
                nd = int(nd) if pd.notna(nd) else 0
                nc = int(nc) if pd.notna(nc) else 0
                pd_, pc = nd / totals[mutant], nc / totals[control]
                md, mc = means[gene].at[mutant, state], means[gene].at[control, state]
                c = w = u = 0.
                if nd and nc:
                    c = (pd_ - pc) * (md + mc) / 2
                    w = (pd_ + pc) * (md - mc) / 2
                    n_shared += 1
                elif nd:
                    u = pd_ * md
                    n_only_d += 1
                elif nc:
                    u = -pc * mc
                    n_only_c += 1
                else:
                    continue
                composition += c
                within += w
                unmatched += u
                component_rows.append([annotation,gene,mutant,control,state,nd,nc,pd_,pc,md,mc,c,w,u])
            delta = population.at[mutant, gene] - population.at[control, gene]
            residual = delta - (composition + within + unmatched)
            if not np.isclose(residual, 0, atol=1e-12, rtol=0):
                raise ValueError(f"Closure residual for {annotation}, {gene}, {mutant}, {control}: {residual}")
            pair_rows.append([annotation,gene,mutant,control,delta,composition,within,unmatched,residual,
                              n_shared,n_only_d,n_only_c])
    pairs = pd.DataFrame(pair_rows, columns=["annotation","gene","deletion","control","observed","composition",
                                             "within","unmatched","residual","shared_labels","deletion_only","control_only"])
    component_cols = ["annotation","gene","deletion","control","state","n_deletion","n_control","p_deletion",
                      "p_control","mean_deletion","mean_control","composition","within","unmatched"]
    pd.DataFrame(component_rows, columns=component_cols).to_csv(output / "state_terms.tsv", sep="\t", index=False)
    pairs.to_csv(output / "pair_terms.tsv", sep="\t", index=False)
    out = []
    for dropped in ("none", *DELETION, *CONTROL):
        keep = pairs[(pairs.deletion != dropped) & (pairs.control != dropped)]
        averages = keep.groupby(["annotation","gene"])[["observed","composition","within","unmatched"]].mean()
        out.append(averages.reset_index().assign(omitted=dropped))
    pd.concat(out, ignore_index=True).to_csv(output / "omission_means.tsv", sep="\t", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--atlas", type=Path, help="E01 calls file aligned by native row_index")
    args = parser.parse_args()
    main(args.data, args.output, args.atlas)
