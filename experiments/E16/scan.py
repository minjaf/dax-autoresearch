"""Check exact fragment support for E16. Run in the E09 analysis directory."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import subprocess
import pandas as pd
from quantify import SAMPLES

TARGETS = {"Gk", "Gk2", "Gykl1", "Gk5", "Nr0b1"}


def count(sample, root):
    out = root / sample / "unique_support.tsv"
    validation = json.loads((root / sample / "validated.json").read_text())
    assert validation["strand"] == "rf"
    args = ["./unique", "count", "unique.tsv", f"fastq/{sample}_1.fq.gz",
            f"fastq/{sample}_2.fq.gz", str(validation["prefix"])]
    if not out.exists():
        tmp = out.with_suffix(".temp")
        with tmp.open("w") as fh:
            subprocess.run(args, stdout=fh, check=True)
        df = pd.read_csv(tmp, sep="\t")
        assert set(df.gene) == TARGETS
        assert (df.groupby("gene").pairs.sum()==validation["n_processed"]).all()
        assert (df[["junction","exon","both"]].max(axis=1) <= df["any"]).all()
        tmp.rename(out)
    print(sample,"done",flush=True)


def main():
    opts = argparse.ArgumentParser(description=__doc__)
    opts.add_argument("root", type=Path)
    opts.add_argument("--workers", type=int, default=6)
    opts.add_argument("--samples", choices=SAMPLES, nargs="+", default=SAMPLES)
    args = opts.parse_args()
    with ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(lambda s: count(s, args.root), args.samples))


if __name__ == "__main__":
    main()
