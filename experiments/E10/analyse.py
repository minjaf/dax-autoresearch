#!/usr/bin/env python3
"""Independent, day-stratified qPCR validation.

Usage: python3 analyse.py wells.tsv output_dir

Writes only deidentified group-level TSVs. Each stage has only one initial plate.
"""
from __future__ import annotations

import itertools
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd


REQUIRED = {
    "day", "plate", "animal", "aliquot", "sex", "genotype",
    "gene", "well", "cq", "ntc",
}
TARGETS = ["Nr0b1", "Sox9", "Wnt4"]
GENES = TARGETS + ["Tbp"]



def fail(message: str) -> None:
    raise SystemExit(f"ERROR: {message}")


def bh_adjust(values: list[float]) -> list[float]:
    """Benjamini–Hochberg adjustment, preserving NaNs."""
    result = [np.nan] * len(values)
    valid = [(i, x) for i, x in enumerate(values) if np.isfinite(x)]
    ordered = sorted(valid, key=lambda item: item[1])
    m = len(ordered)
    running = 1.0
    for rank0 in range(m - 1, -1, -1):
        i, p = ordered[rank0]
        rank = rank0 + 1
        running = min(running, p * m / rank)
        result[i] = min(1.0, running)
    return result


def exact_permutation(a: np.ndarray, b: np.ndarray) -> float:
    """Exact two-sided permutation p-value for the difference in means."""
    values = np.concatenate([a, b]).astype(float)
    n_a = len(a)
    observed = float(np.mean(a) - np.mean(b))
    total = math.comb(len(values), n_a)
    # Exhaustively enumerate assignments; avoid silently substituting an
    # approximate test if a group is too large for practical enumeration.
    if total > 2_000_000:
        return np.nan
    extreme = 0
    tolerance = 1e-12
    all_indices = range(len(values))
    for selected in itertools.combinations(all_indices, n_a):
        mask = np.zeros(len(values), dtype=bool)
        mask[list(selected)] = True
        difference = float(values[mask].mean() - values[~mask].mean())
        if abs(difference) >= abs(observed) - tolerance:
            extreme += 1
    return extreme / total


def read_input(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing = REQUIRED - set(df.columns)
    if missing:
        fail(f"missing columns: {', '.join(sorted(missing))}")

    df["day"] = pd.to_numeric(df["day"], errors="coerce")
    if df["day"].isna().any() or (df["day"] % 1 != 0).any():
        fail("day must contain integers")
    df["day"] = df["day"].astype(int)

    for col in ["plate", "animal", "aliquot", "gene", "well"]:
        df[col] = df[col].str.strip()
        if (df[col] == "").any():
            fail(f"{col} contains blank identifiers")

    df["well"] = df["well"].str.strip()
    if df.duplicated(["plate", "well"]).any():
        examples = df.loc[df.duplicated(["plate", "well"], keep=False),
                          ["plate", "well"]].head(6)
        fail("duplicate well IDs within plate: " +
             "; ".join(f"{r.plate}/{r.well}" for r in examples.itertuples()))

    df["sex"] = df["sex"].str.strip()
    df["genotype"] = df["genotype"].str.strip()
    valid_sex = {"XY", "XX", "?"}
    valid_genotype = {"del", "wt", "?"}
    if not set(df["sex"]).issubset(valid_sex):
        fail("sex values must be XY, XX, or ?")
    if not set(df["genotype"]).issubset(valid_genotype):
        fail("genotype values must be del, wt, or ?")

    df["ntc"] = pd.to_numeric(df["ntc"], errors="coerce")
    if df["ntc"].isna().any() or not set(df["ntc"].unique()).issubset({0, 1}):
        fail("ntc must contain only 0 or 1")
    df["ntc"] = df["ntc"].astype(int)

    cq_text = df["cq"].str.strip()
    df["cq"] = pd.to_numeric(cq_text.replace("", np.nan), errors="coerce")
    invalid = cq_text.ne("") & (~np.isfinite(df["cq"]) | (df["cq"] <= 0))
    if invalid.any():
        fail("cq must be blank or a positive finite number")

    if not set(df["gene"]).issubset(set(GENES)):
        fail("unexpected gene value; expected Nr0b1, Sox9, Wnt4, or Tbp")

    samples = df[df["ntc"] == 0].copy()
    if (samples["animal"].str.strip() == "").any():
        fail("sample row has blank animal")
    # Animal-level sex/genotype keys must be consistent, including unknown
    # labels; unknown samples are excluded only after consistency checks.
    keys = samples.groupby(["day", "animal"], dropna=False)[
        ["sex", "genotype"]
    ].nunique()
    conflicting = keys[(keys["sex"] > 1) | (keys["genotype"] > 1)]
    if not conflicting.empty:
        fail("conflicting sex/genotype keys for animal(s): " +
             ", ".join(f"day {day} animal {animal}"
                       for day, animal in conflicting.index.tolist()))

    # An animal must not be assigned to multiple plates on one day.
    plate_counts = samples.groupby(["day", "animal"])["plate"].nunique()
    if (plate_counts > 1).any():
        fail("animal appears on multiple plates within a day")

    if (samples.groupby("day")["plate"].nunique() > 1).any():
        fail("expanded multi-plate data require run-aware analysis")
    if not set(samples["day"]).issubset(set(range(11, 16))):
        fail("unsupported stage")
    if not set(df["day"]).issubset(set(samples["day"])):
        fail("day has no sample wells")
    return df


def build_tables(df):
    """Average valid technical wells, then reference within an aliquot."""
    control = df[df.ntc == 1]
    sample = df[df.ntc == 0]
    keys = ["day", "plate", "animal", "aliquot", "sex", "genotype"]
    summaries, normalized = [], []
    for day, data in sample.groupby("day"):
        base = data[keys].drop_duplicates().set_index(keys)
        means = {}
        for gene in GENES:
            agg = data[data.gene == gene].groupby(keys).cq.agg(
                ["size", "count", "mean", "min", "max"])
            x = base.join(agg)
            ntc = control[(control.day == day) & (control.gene == gene)].cq
            paired = (x["size"] == 2) & (x["count"] == 2)
            discordant = paired & (x["max"] - x["min"] > 1.0 + 1e-10)
            strict = paired & ~discordant & (x["max"] < 35)
            summaries.append(dict(
                day=day, gene=gene, specimens=data.animal.nunique(), aliquots=len(x),
                missing_assay=x["size"].isna().sum(),
                partial_or_failed=(x["size"].notna() & ~paired).sum(),
                paired=paired.sum(), discordant=discordant.sum(),
                late_pairs=(paired & (x["max"] >= 35)).sum(),
                max_pair_span=(x["max"] - x["min"]).where(paired).max(),
                strict=strict.sum(), ntc_wells=len(ntc), ntc_detected=ntc.count(),
                ntc_min_cq=ntc.min()))
            means[gene] = dict(paired=x["mean"].where(paired), strict=x["mean"].where(strict))
        for mode in ("paired", "strict"):
            for gene in TARGETS:
                ref = means["Tbp"][mode]
                target = means[gene][mode]
                x = pd.DataFrame({"ref": ref, "target": target, "value": ref - target})
                x = x.dropna().reset_index()
                x = x[(x.sex != "?") & (x.genotype != "?")]
                # A sample can have two split aliquots. Give each embryo one vote.
                x = x.groupby(["day", "animal", "sex", "genotype"], as_index=False)[
                    ["ref", "target", "value"]].mean()
                normalized.append(x.assign(mode=mode, gene=gene))
    return pd.concat(normalized, ignore_index=True), pd.DataFrame(summaries)


def contrast(x, y):
    """Suppress quantitative summaries when either group has <2 specimens."""
    result = dict(n_a=len(x), n_b=len(y))
    if min(len(x), len(y)) < 2:
        return result
    a, b = x.value.to_numpy(), y.value.to_numpy()
    effect = a.mean() - b.mean()
    loo = [np.delete(a, i).mean() - b.mean() for i in range(len(a))]
    loo += [a.mean() - np.delete(b, i).mean() for i in range(len(b))]
    result.update(
        difference_Tbp_Cq=x.ref.mean() - y.ref.mean(),
        difference_target_Cq=x.target.mean() - y.target.mean(),
        effect_cycles=effect, fold_if_doubling=2.0 ** effect,
        loo_min=min(loo), loo_max=max(loo), exact_p=exact_permutation(a, b))
    return result


def compare(data, days):
    results = []
    for mode, day, gene in itertools.product(["paired", "strict"], days, TARGETS):
        table = data[(data.day == day) & (data["mode"] == mode) & (data.gene == gene)]
        for label in ("XY", "XX", "WT"):
            if label == "WT":
                t = table[table.genotype == "wt"]
                a, b = t[t.sex == "XY"], t[t.sex == "XX"]
                family = "XY_minus_XX"
            else:
                t = table[table.sex == label]
                a, b = t[t.genotype == "del"], t[t.genotype == "wt"]
                family = "del_minus_wt"
            results.append(dict(rule=mode, day=day, gene=gene, family=family,
                                stratum=label, **contrast(a, b)))
    out = pd.DataFrame(results)
    if "exact_p" not in out:
        out["exact_p"] = np.nan
    out["bh_q"] = out.groupby(["rule", "family"]).exact_p.transform(
        lambda p: bh_adjust(p.tolist()))
    return out


if __name__ == "__main__":
    if len(sys.argv) != 3:
        fail("usage: python3 analyse.py wells.tsv output_dir")
    df = read_input(sys.argv[1])
    out = Path(sys.argv[2])
    out.mkdir(exist_ok=True, parents=True)
    animals, qc = build_tables(df)
    contrasts = compare(animals, sorted(df.day.unique()))
    for name, table in [("quality", qc), ("contrasts", contrasts)]:
        table.to_csv(out / (name + ".tsv"), sep="\t", index=False,
                     float_format="%.6g", na_rep="NA")
