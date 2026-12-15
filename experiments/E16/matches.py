"""Concordance of slide-reported adult DEGs with reprocessing of the same libraries."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

prefix = Path(sys.argv[1])
original = pd.read_csv(sys.argv[2], sep="\t", keep_default_na=False)
assert not original.duplicated(["tissue","symbol"]).any()
assert (original.log2FC != 0).all()
sterol = {"Sqle", "Mvd", "Cyp51", "Fdft1", "Msmo1", "Idi1", "Hmgcs1", "Fdps", "Hsd17b7", "Lss"}


def summarize(tissue, n, frame):
    a, b = np.sign(frame.reported_log2FC), np.sign(frame.delta)
    assert frame[["reported_log2FC","delta","loo_min","loo_max"]].notna().all().all()
    def rho(x):
        return spearmanr(frame.reported_log2FC, x).statistic if len(frame)>1 else np.nan
    return {
        "tissue": tissue, "original_reported": n, "usable": len(frame),
        "matching_direction": int((a==b).sum()), "conflicting_direction": int((a*b<0).sum()),
        "exact_zero_delta": int((b==0).sum()),
        "loo_matching_sign_both_bounds": int(((a==np.sign(frame.loo_min)) &
                                               (a==np.sign(frame.loo_max))).sum()),
        "spearman_reported_vs_delta": rho(frame.delta),
        "spearman_reported_vs_tpm_ratio_sensitivity": rho(frame.sensitivity_delta),
    }


matches, summary, missing = [], [], set()
for tissue in ("t","ep","ad","ad_excluding_degraded"):
    source_tissue = "ad" if tissue == "ad_excluding_degraded" else tissue
    effects = pd.read_csv(prefix / f"effects_{tissue}.tsv", sep="\t", keep_default_na=False)
    reported = original[original.tissue == source_tissue]
    effect = effects[~effects.name.duplicated(keep=False)]
    frame = reported.merge(effect, left_on="symbol", right_on="name", validate="one_to_one")
    frame = frame.rename(columns={"log2FC":"reported_log2FC"}).assign(tissue=tissue)
    missing.update(set(reported.symbol)-set(frame.symbol))
    frame["sensitivity_delta"] = np.log2((frame.inv_tpm+0.1)/(frame.wt_tpm+0.1))
    matches.append(frame)
    summary.append(summarize(tissue, len(reported), frame))
    if source_tissue=="ad":
        subset = frame[frame.symbol.isin(sterol)]
        summary.append(summarize(tissue+"_sterol_subset", reported.symbol.isin(sterol).sum(), subset))

pd.concat(matches,ignore_index=True).to_csv(prefix/"slide_matches.tsv", sep="\t",index=False)
pd.DataFrame(summary).to_csv(prefix/"slide_summary.tsv", sep="\t",index=False)
print(pd.DataFrame(summary).round(3).to_string(index=False))
print("Missing/ambiguous symbols:", ", ".join(sorted(missing)))
