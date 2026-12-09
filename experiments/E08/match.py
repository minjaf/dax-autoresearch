"""Standardize fetal Sertoli expression to shared maturation and depth strata."""
import argparse
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix


MICE = ("1A5", "2C3", "1B4", "2B6")
MARKERS = ("Amh", "Dhh", "Dmrt1", "Cldn11")
COHORTS = {
    "manual_Sertoli": ("celltype_manual", "sertoli cells"),
    "custom_Sertoli": ("celltype_custom_majority_voting", "Sertoli cell"),
    "manual_early_Sertoli": ("celltype_manual", "early sertoli cells"),
}


def balanced_median(frame, column):
    sorted_cells = frame.sort_values(column, kind="stable")
    n = sorted_cells.mouse.value_counts()
    weights = sorted_cells.mouse.map({m: 1 / (len(MICE) * n[m]) for m in MICE})
    return sorted_cells[column].iat[np.searchsorted(weights.cumsum(), 0.5)]


def load_cells(source):
    root = source / "raw-csr"
    assert (root / "complete").is_file()
    matrix = csr_matrix(
        tuple(np.load(root / f"{k}.npy", mmap_mode="r") for k in ("data", "indices", "indptr")),
        shape=tuple(json.loads((root / "shape.json").read_text())), copy=False,
    )
    obs = pd.read_csv(source / "observations.tsv", sep="\t", keep_default_na=False)
    g = pd.read_csv(source / "raw-var-names.tsv", sep="\t", keep_default_na=False).iloc[:, 0]
    assert matrix.shape == (len(obs), len(g)) and obs.iloc[:, 0].is_unique and g.is_unique
    assert set(obs.mouse) == set(MICE)
    look = {v: i for i, v in enumerate(g)}
    selected = matrix[:, [look[x] for x in (*MARKERS, "Nr0b1")]].toarray().astype(float)
    obs["maturation"] = selected[:, :-1].mean(axis=1)
    obs["expression"] = np.expm1(selected[:, -1])
    obs["detected"] = obs.expression.gt(0).astype(float)
    hb = [v for v in g if v.casefold().startswith(("hba-", "hbb-")) or v.casefold() in ("hba", "hbb")]
    assert len(hb) > 0
    sub = matrix[:, [look[x] for x in hb]].tocsr().astype(np.float64)
    sub.data = np.expm1(sub.data)
    # Direct denominator over all native features in each cell, on the linear scale.
    sums = np.empty(matrix.shape[0], dtype=np.float64)
    for start in range(0, len(sums), 1024):
        stop = min(start + 1024, len(sums))
        block = matrix[start:stop].astype(np.float64)
        block.data = np.expm1(block.data)
        sums[start:stop] = np.asarray(block.sum(axis=1)).ravel()
    assert np.isfinite(sums).all() and np.all(sums > 0)
    obs["linear_total"] = sums
    obs["hb_fraction"] = np.asarray(sub.sum(axis=1)).ravel() / sums
    assert obs.hb_fraction.between(0, 1.00001).all() and np.isfinite(selected).all()
    return obs, hb


def run(source, output):
    output.mkdir(exist_ok=True, parents=True)
    obs, hemoglobins = load_cells(source)
    meta, strata, animals, differences, diagnostics = [], [], [], [], []
    for cohort, (field, label) in COHORTS.items():
        f = obs.loc[obs[field].eq(label)].copy()
        depth_cut = balanced_median(f, "total_counts")
        mark_cut = balanced_median(f, "maturation")
        f["stratum"] = (2*f.total_counts.gt(depth_cut).astype(int) + f.maturation.gt(mark_cut).astype(int))
        filtered = f.loc[f.hb_fraction <= 0.05]
        stage = {"all": f, "low_globin": filtered}
        counts = {k: pd.crosstab(fr.mouse, fr.stratum).reindex(index=MICE, columns=range(4), fill_value=0)
                  for k, fr in stage.items()}
        # Diagnostic fits keep the original maturation and depth boundaries.
        for name, ids, conditions in (("unfiltered_only", MICE, ("all",)),
                                      ("omit_deep_control", MICE[:3], ("all", "low_globin"))):
            shared = [s for s in range(4) if all((counts[k].loc[list(ids), s] >= 5).all() for k in conditions)]
            if not shared:
                continue
            reference = counts["all"].loc[list(ids), shared]
            ws = reference.div(reference.sum(axis=1), axis=0).mean(axis=0)
            for k in conditions:
                state_means = stage[k].groupby(["mouse","stratum"])[["expression","detected"]].mean()
                for m in ids:
                    ns = counts[k].loc[m]
                    e = state_means.loc[m].reindex(shared).mul(ws, axis=0).sum()
                    retained = int(ns.loc[shared].sum())
                    diagnostics.append([cohort,name,k,m,",".join(map(str,shared)),int(ns.sum()),retained,
                                        retained/ns.sum(),e.expression,e.detected])
        common = [s for s in range(4) if all((n[s] >= 5).all() for n in counts.values())]
        weights = pd.Series(dtype=float)
        if common:
            original = counts["all"].loc[:, common]
            weights = original.div(original.sum(axis=1), axis=0).mean(axis=0)
            assert np.isclose(weights.sum(), 1)
        post = counts["low_globin"]
        post_retained = post.loc[:, common].sum(axis=1)
        post_coverage = post_retained / post.sum(axis=1)
        adequate = len(common) >= 2 and post_retained.min() >= 20 and post_coverage.min() >= 0.5
        meta.append([cohort, depth_cut, mark_cut, ",".join(map(str, common)), bool(adequate),
                     ",".join(MARKERS), ",".join(hemoglobins)])
        for condition, frame in stage.items():
            n = counts[condition]
            for m, s in itertools.product(MICE, range(4)):
                strata.append([cohort,condition,m,s,int(n.at[m,s]),s in common,weights.get(s,np.nan)])
            estimates = {}
            for mouse in MICE:
                cells = frame.loc[frame.mouse.eq(mouse)]
                subset = cells.loc[cells.stratum.isin(common)]
                if len(subset):
                    means = subset.groupby("stratum")[["expression","detected"]].mean().reindex(common)
                    assert means.notna().all().all()
                    normalized = means.mul(weights, axis=0).sum()
                    weighted_mean = normalized.expression
                    detection = normalized.detected
                else:
                    weighted_mean = detection = np.nan
                estimates[mouse] = (weighted_mean, detection)
                animals.append([cohort,condition,mouse,len(cells),len(subset),
                                len(subset)/len(cells) if len(cells) else np.nan,
                                cells.expression.mean(),cells.detected.mean(),weighted_mean,detection])
            for mutant, control in itertools.product(MICE[:2], MICE[2:]):
                d, w = estimates[mutant], estimates[control]
                differences.append([cohort,condition,mutant,control,d[0]-w[0],d[1]-w[1],bool(adequate)])
    def save(file, rows, columns):
        pd.DataFrame(rows, columns=columns.split()).to_csv(output / file, sep="\t", index=False)
    save("support.tsv",meta,"cohort depth_median maturation_median common_strata adequate markers hemoglobins")
    save("strata.tsv",strata,"cohort condition mouse stratum n common weight")
    save("animals.tsv",animals,"cohort condition mouse eligible retained coverage crude_mean crude_detection matched_mean matched_detection")
    save("contrasts.tsv",differences,"cohort condition deletion control delta_mean delta_detection adequate")
    save("sensitivity.tsv",diagnostics,"cohort diagnostic condition mouse shared_strata eligible retained coverage matched_mean matched_detection")
    save("normalization.tsv",[(obs.linear_total.min(),obs.linear_total.max())],"min_all_feature_linear_sum max_all_feature_linear_sum")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.source, args.output)
