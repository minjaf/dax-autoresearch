"""Extract and independently verify the ten preselected markers in original pseudobulk exports."""
import argparse
import csv
import hashlib
import math
from pathlib import Path
from statistics import mean


MICE = ("1A5", "2C3", "1B4", "2B6")
GENES = ("Nr0b1", "Sox9", "Gk", "Amh", "Dhh", "Dmrt1", "Insl3", "Cyp17a1", "Cyp21a1", "Cyp11b1")


def export(data_dir, out_dir):
    out_dir.mkdir(exist_ok=True, parents=True)
    rows, summaries, files = [], [], []
    for scheme in ("whole", "manual", "custom"):
        stem = "by_mouse" if scheme == "whole" else scheme
        matrix = data_dir / f"pdata_{stem}_expression_matrix.csv"
        sample_map = {("all cells", m): m for m in MICE}
        if scheme != "whole":
            meta = data_dir / f"metadata_{scheme}1.csv"
            sample_map = {}
            with meta.open(newline="") as handle:
                reader = csv.DictReader(handle)
                state_field, = [k for k in reader.fieldnames if k.startswith("celltype_")]
                for row in reader:
                    key = row[state_field], row["mouse"]
                    assert key not in sample_map and row["mouse"] in MICE
                    sample_map[key] = row["group"]
            files.append(meta)
        files.append(matrix)
        selected = {}
        n_features = 0
        with matrix.open(newline="") as handle:
            reader = csv.reader(handle)
            samples = next(reader)[1:]
            assert len(set(samples)) == len(samples) and set(samples) == set(sample_map.values())
            sums = [0.] * len(samples)
            for gene, *raw in reader:
                n_features += 1
                values = [float(element) for element in raw]
                assert len(values) == len(samples) and all(v >= 0 and math.isfinite(v) for v in values)
                sums = [a+b for a,b in zip(sums, values)]
                if gene in GENES or gene in ("Dax1", "Ahch", "Gyk", "D930012N15Rik"):
                    assert gene not in selected
                    selected[gene] = dict(zip(samples, values))
        present = ",".join(g for g in selected)
        summaries.append((scheme, n_features, len(samples), min(sums), max(sums), present))
        for state in sorted({state for state, _ in sample_map}):
            for gene in GENES:
                aliases = {"Nr0b1": ("Nr0b1", "Dax1", "Ahch"), "Gk": ("Gk", "Gyk", "D930012N15Rik")}
                matches = [g for g in aliases.get(gene, (gene,)) if g in selected]
                if len(matches) > 1:
                    raise ValueError(f"Ambiguous aliases for {gene} in {scheme}: {matches}")
                cols = [sample_map.get((state, m)) for m in MICE]
                values = [selected[matches[0]].get(c) if matches else None for c in cols]
                full = all(v is not None for v in values)
                status = "complete" if full else ("absent feature" if not matches else "absent sample")
                summary = [scheme, state, gene, matches[0] if matches else "", status, *values]
                comparisons = [None] * 13
                if full:
                    a,b,c,d = [math.log2(1.0 + v) for v in values]
                    pairs = [a-c, a-d, b-c, b-d]
                    loo = [b-mean([c,d]), a-mean([c,d]), mean([a,b])-d, mean([a,b])-c]
                    comparisons = [mean(values[:2])-mean(values[2:]), mean([a,b])-mean([c,d]),
                                   sum(v>0 for v in pairs), sum(v<0 for v in pairs), sum(v==0 for v in pairs),
                                   *pairs, *loo]
                rows.append(summary + comparisons)
    def write(name, header, data):
        with (out_dir / name).open("w", newline="") as h:
            writer = csv.writer(h, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(data)
    write("baseline.tsv", ["annotation","state","gene","source_symbol","status",*MICE,
          "delta_cpm","delta_mean_log2_cpm_plus_1","positive_pairs","negative_pairs","tied_pairs",
          "1A5_minus_1B4","1A5_minus_2B6","2C3_minus_1B4","2C3_minus_2B6",
          *[f"drop_{m}" for m in MICE]], rows)
    write("scale_checks.tsv", ["annotation","features","columns","min_column_sum","max_column_sum","retained_markers"], summaries)
    write("inputs.tsv", ["filename","bytes","sha256"], [(f.name, f.stat().st_size, hashlib.sha256(f.read_bytes()).hexdigest()) for f in files])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_dir", type=Path)
    parser.add_argument("out_dir", type=Path)
    args = parser.parse_args()
    export(args.data_dir, args.out_dir)
