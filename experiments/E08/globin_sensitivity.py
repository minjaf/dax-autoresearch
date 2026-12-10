"""Check four prespecified diagnostic globin cutoffs using the E08 matching design."""
import argparse
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

from match import COHORTS, MICE, balanced_median, load_cells


THRESHOLDS = (0.05, 0.075, 0.10, 0.15, 0.20, None)


def count_strata(cells):
    return pd.crosstab(cells.mouse, cells.stratum).reindex(
        index=MICE, columns=range(4), fill_value=0
    )


def summarize_cohort(cohort, cells):
    cells = cells.copy()
    depth_cut = balanced_median(cells, "total_counts")
    maturation_cut = balanced_median(cells, "maturation")
    cells["stratum"] = (2 * cells.total_counts.gt(depth_cut).astype(int)
                        + cells.maturation.gt(maturation_cut).astype(int))
    original = count_strata(cells)
    summaries, mouse_details = [], []
    for cutoff in THRESHOLDS:
        kept = cells if cutoff is None else cells.loc[cells.hb_fraction <= cutoff]
        filtered = count_strata(kept)
        common = original.columns[(original.ge(5) & filtered.ge(5)).all(axis=0)]
        eligible = filtered.sum(axis=1)
        retained = filtered.loc[:, common].sum(axis=1)
        coverage = retained / eligible.replace(0, np.nan)
        accepted = (len(common) >= 2 and retained.ge(20).all()
                    and coverage.notna().all() and coverage.ge(0.50).all())
        row = dict(cohort=cohort, cutoff_pct="none" if cutoff is None else 100 * cutoff,
                   common_strata=len(common), min_retained=int(retained.min()),
                   min_coverage=coverage.min() if coverage.notna().all() else np.nan,
                   mice_with_zero_eligible=int(eligible.eq(0).sum()),
                   accepted=bool(accepted), lower_pairs=np.nan, tied_pairs=np.nan,
                   min_difference=np.nan, max_difference=np.nan)
        means = pd.Series(np.nan, index=MICE, dtype=float)
        if accepted:
            original_shared = original.loc[:, common]
            weights = original_shared.div(original_shared.sum(axis=1), axis=0).mean(axis=0)
            assert np.isclose(weights.sum(), 1)
            means_in_strata = (kept.groupby(["mouse", "stratum"])["expression"]
                               .mean().unstack().reindex(index=MICE, columns=common))
            assert means_in_strata.notna().all().all()
            means = means_in_strata.mul(weights, axis=1).sum(axis=1)
            differences = np.array([means.loc[d] - means.loc[c] for d, c
                                    in itertools.product(MICE[:2], MICE[2:])])
            row.update(lower_pairs=int((differences < 0).sum()),
                       tied_pairs=int((differences == 0).sum()),
                       min_difference=float(differences.min()),
                       max_difference=float(differences.max()))
        summaries.append(row)
        for m in MICE:
            mouse_details.append(dict(cohort=cohort, cutoff_pct=row["cutoff_pct"], mouse=m,
                                      depth_cut=depth_cut, maturation_cut=maturation_cut,
                                      common_strata=",".join(map(str, common)), eligible=eligible[m],
                                      retained=retained[m], coverage=coverage[m], mean=means[m]))
    return summaries, mouse_details


def run(data, output):
    obs, _ = load_cells(data)
    summary, detail = [], []
    for cohort, (column, label) in COHORTS.items():
        rows, mice = summarize_cohort(cohort, obs.loc[obs[column].eq(label)])
        summary.extend(rows)
        detail.extend(mice)
    output.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(summary).to_csv(output / "summary.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(detail).to_csv(output / "mouse-details.tsv", sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.data, args.output)
