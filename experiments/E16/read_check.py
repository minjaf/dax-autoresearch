"""Summarize per-animal exact read evidence and independent technical slices."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from quantify import SAMPLES
from locality import paired

root = Path(sys.argv[1])
reads = pd.concat([pd.read_csv(root/s/"unique_support.tsv",sep="\t").assign(sample=s)
                   for s in SAMPLES], ignore_index=True)
assert set(reads["slice"]) in [{0,1},{0,1,2}]
assert all(len(f)==len(SAMPLES)*5 for _,f in reads.groupby("slice"))
reads.to_csv(root/"exact_fragments.tsv",sep="\t",index=False)
print("Conflicting fragments", reads.drop_duplicates(["sample","slice"]).conflicts.sum())
result, paired_tables = [],[]
for block, frame in [("all",reads)]+list(reads.groupby("slice")):
    counts = frame.groupby(["gene","sample"]).sum(numeric_only=True).reset_index()
    for kind in ["any","exon","junction","both"]:
        counts["cpm"] = counts[kind]*1e6/counts.pairs
        matrix = counts.pivot(index="gene",columns="sample",values="cpm")
        matrix["name"] = matrix.index
        # paired() compares mean log2(CPM+1) ep-minus-testis by genotype, eight mice.
        paired_tables.append(paired(matrix).assign(block=block,kind=kind))
        for tissue in ["t","ep","ad","ad_excluding_degraded"]:
            subset = counts[counts["sample"].str.endswith("_"+tissue.split("_")[0])]
            if tissue=="ad_excluding_degraded":
                subset = subset[subset["sample"]!="c5_ad"]
            for gene,f in subset.groupby("gene"):
                inv = f["sample"].str.startswith("d")
                wt, mut = f.loc[~inv,"cpm"], f.loc[inv,"cpm"]
                result.append(dict(block=block, kind=kind,tissue=tissue,gene=gene,
                    wt_fragments=f.loc[~inv,kind].sum(),inv_fragments=f.loc[inv,kind].sum(),
                    wt_positive=(wt>0).sum(),inv_positive=(mut>0).sum(),
                    wt_cpm=wt.mean(),inv_cpm=mut.mean(),delta=np.log2(mut+1).mean()-np.log2(wt+1).mean(),
                    higher=(mut.to_numpy()[:,None]>wt.to_numpy()).sum(),
                    lower=(mut.to_numpy()[:,None]<wt.to_numpy()).sum()))
table = pd.DataFrame(result)
pairs = pd.concat(paired_tables,ignore_index=True)
table.to_csv(root/"exact_groups.tsv",sep="\t",index=False)
pairs.to_csv(root/"exact_paired.tsv",sep="\t",index=False)
focus = (table.block=="all") & (table.kind!="exon") & table.tissue.isin(["t","ep"])
print(table[focus & (table.gene.isin(["Gk","Nr0b1"]) | (table.kind=="any"))].round(3).to_string(index=False))
print(pairs[pairs.name.isin(["Nr0b1","Gk"]) & (pairs.kind=="any")].round(3).to_string(index=False))
