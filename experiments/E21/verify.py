"""Check reproducibility of complete adult RNA and exact counts against the nested prefix.

Run from the private E09/E16 working directory. This program writes aggregate
results only. Each physical sample contributes one denominator per technical
slice. The animal is paired across tissues and is never paired across genotypes.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

from quantify import SAMPLES
import os
degraded = os.environ["DEGRADED_ADRENAL"]
assert degraded in SAMPLES and degraded.startswith("c") and degraded.endswith("_ad")
from locality import paired

targets = ["Gk", "Nr0b1", "Gk2", "Gykl1", "Gk5"]
prefix_dir, full_dir = map(Path, sys.argv[1:3])


def expression(root):
    data = pd.read_csv(root / "gene_tpm.tsv", sep="\t",keep_default_na=False)
    assert data.columns.tolist() == ["gene", *SAMPLES, "name"]
    assert data.gene.is_unique and set(data.name) >= set(targets)
    x = data.set_index("gene").sort_index()
    a = x[SAMPLES].to_numpy(dtype=float)
    assert np.isfinite(a).all() and (a>=0).all()
    assert np.allclose(a.sum(axis=0),1_000_000,rtol=0,atol=10)
    return x


def reads(root, sizes):
    frame = pd.read_csv(root / "exact_fragments.tsv", sep="\t")
    grid = pd.MultiIndex.from_product([sizes, targets, SAMPLES],names=["slice","gene","sample"])
    y = frame.set_index(["slice","gene","sample"]).sort_index()
    assert y.index.is_unique and y.index.equals(grid.sort_values())
    assert (y>=0).all().all() and (y["any"]>=y[["exon","junction","both"]].max(axis=1)).all()
    assert (frame.groupby(["slice","sample"]).pairs.nunique()==1).all()
    assert (frame.loc[frame.slice==0,"pairs"]==500000).all()
    assert (frame.loc[frame.slice==1,"pairs"]==1500000).all()
    qc = pd.read_csv(root/"qc.tsv",sep="\t",index_col="sample")
    by_library = frame.drop_duplicates(["slice","sample"]).groupby("sample").pairs.sum()
    assert np.array_equal(qc.loc[SAMPLES,"pairs"].to_numpy(), by_library.loc[SAMPLES].to_numpy())
    return y, qc


prefix = expression(prefix_dir)
full = expression(full_dir)
assert full.name.equals(prefix.name)
p_frag, p_qc = reads(prefix_dir,[0,1])
f_frag, f_qc = reads(full_dir,[0,1,2])
pd.testing.assert_frame_equal(p_frag, f_frag.loc[[0,1]], check_exact=True)
assert f_qc.pairs.sum()==547559141

# Recalculate per-library concordance. Only aggregate summaries leave the working directory.
errors=[]
for s in SAMPLES:
    a,b = np.log2(prefix[s]+1), np.log2(full[s]+1)
    mask = full[s]>=1
    errors.append(dict(tissue=s.split("_")[1],correlation=a.corr(b),
                       absolute_error=(a[mask]-b[mask]).abs().mean(),mapping=f_qc.loc[s,"mapping"]))
quality = pd.DataFrame(errors).groupby("tissue").agg(["min","median","max"])
quality.columns=["_".join(c) for c in quality.columns]
quality.to_csv(full_dir/"prefix_quality.tsv",sep="\t")
print(quality.round(5).to_string())

# Recompute contrasts on disjoint reads, combining counts across slices within mouse first.
effects,interactions=[],[]
for label,subset in [("first_2M",p_frag),("after_2M",f_frag.loc[[2]]),("complete",f_frag)]:
    counts = subset.groupby(level=["gene","sample"]).sum()
    for key in ["any","both","junction"]:
        x = (1e6*counts[key]/counts.pairs).unstack("sample")
        x["name"] = x.index
        interactions.append(paired(x).assign(depth=label,evidence=key))
        for tissue in ("ep","t","ad","ad_excluding_degraded"):
            cols=[s for s in SAMPLES if s.endswith("_"+tissue.split("_")[0])
                  and (tissue!="ad_excluding_degraded" or s!=degraded)]
            inv=np.array([s.startswith("d") for s in cols])
            cpm=x[cols].to_numpy()
            y=np.log2(cpm+1)
            def difference(mask):
                return y[:,inv&mask].mean(axis=1)-y[:,(~inv)&mask].mean(axis=1)
            loo=np.stack([difference(np.arange(len(inv))!=i) for i in range(len(inv))])
            comparisons=cpm[:,inv,None]-cpm[:,None,~inv]
            effects.append(pd.DataFrame(dict(tissue=tissue,depth=label,evidence=key,gene=x.index,
                wt_cpm=cpm[:,~inv].mean(axis=1),inv_cpm=cpm[:,inv].mean(axis=1),
                delta=difference(np.ones(len(inv),dtype=bool)),loo_min=loo.min(0),loo_max=loo.max(0),
                higher=(comparisons>0).sum(axis=(1,2)), lower=(comparisons<0).sum(axis=(1,2)))))
effects=pd.concat(effects,ignore_index=True)
interactions=pd.concat(interactions,ignore_index=True)
effects.to_csv(full_dir/"depth_effects.tsv",sep="\t",index=False)
interactions.to_csv(full_dir/"depth_paired.tsv",sep="\t",index=False)
print(interactions[interactions.name.isin(["Nr0b1","Gk"])].round(4).to_string(index=False))
print(effects[effects.gene.isin(["Nr0b1","Gk"]) & (effects.evidence=="any")].round(4).to_string(index=False))
