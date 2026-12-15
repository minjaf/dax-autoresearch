"""Export isoforms, marker contrasts and paired tissue effects using one row of evidence per mouse."""
from itertools import combinations
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from quantify import SAMPLES

LOCI = ["Nr0b1", "Gk", "5430427O19Rik", "Tab3", "Samt3", "Mageb4"]
PRIORITY = ("Nell2 Gm1673 Ros1 Etv1 Etv4 Etv5 Ovch2 Adam28 Tmem217 Slc9c1 "
            "Crisp1 Gpx5 Rnase10 Foxi1 Atp6v1b1 Atp6v0a4 Tnp1 Prm1 Tnp2 Prm2 Akap4 Odf2").split()

def paired(x):
    mice = sorted(s[:-2] for s in SAMPLES if s.endswith("_t"))
    inv = np.array([m.startswith("d") for m in mice])
    diff = np.log2(x[[m+"_ep" for m in mice]].to_numpy()+1) - np.log2(x[[m+"_t" for m in mice]].to_numpy()+1)
    delta = diff[:,inv].mean(axis=1) - diff[:,~inv].mean(axis=1)
    null,loo = [],[]
    for i in range(len(mice)):
        keep = np.arange(len(mice))!=i
        loo.append(diff[:,inv & keep].mean(1)-diff[:,~inv & keep].mean(1))
    for group in combinations(range(len(mice)), int(inv.sum())):
        a = np.isin(np.arange(len(mice)),group)
        null.append(diff[:,a].mean(1) - diff[:,~a].mean(1))
    p = (np.abs(null)>=np.abs(delta)[None,:]-1e-10).mean(axis=0)
    return pd.DataFrame(dict(name=x.name, delta=delta, lo=np.min(loo,axis=0), hi=np.max(loo,axis=0),
                             p_two_sided_unadjusted=p))

def run(folder, features):
    tx = pd.read_csv(features, sep="\t", names=["tx", "gene", "name", "biotype"], keep_default_na=False)
    ids = tx[tx.name.isin(LOCI)]
    isoforms = []
    for sample in SAMPLES:
        expr = pd.read_csv(folder / sample / "abundance.tsv", sep="\t")
        isoforms.append(ids.merge(expr, left_on="tx", right_on="target_id", validate="one_to_one").assign(sample=sample))
    pd.concat(isoforms,ignore_index=True).drop(columns="target_id").to_csv(folder / "locus_isoforms.tsv",index=False,sep="\t")
    tpm = pd.read_csv(folder / "gene_tpm.tsv",sep="\t",index_col=0,keep_default_na=False)
    panel = tpm.loc[tpm.name.isin(LOCI+PRIORITY)]
    assert panel.name.is_unique
    print("Missing", sorted(set(LOCI+PRIORITY)-set(panel.name)))
    out=[]
    for tissue in ["ad","ad_excluding_degraded","ep","t"]:
        table = pd.read_csv(folder / f"effects_{tissue}.tsv",sep="\t",index_col=0,keep_default_na=False)
        table = table.loc[panel.index].assign(tissue=tissue,name=panel.name)
        out.append(table)
    ranked = pd.concat(out)
    ranked.to_csv(folder / "locus_markers.tsv",sep="\t")
    # Permute genotype labels across eight mice, preserving each mouse's two tissues.
    effects = paired(panel)
    effects.to_csv(folder / "paired_tissues.tsv",sep="\t")
    print(effects.loc[effects.name.isin(LOCI)].round(3).to_string(index=False))
    print(ranked.loc[ranked.tissue.isin(["t","ep"]) & ranked.name.isin(LOCI+PRIORITY[:10]),
                     ["tissue","name","wt_tpm","inv_tpm","delta","loo_min","loo_max"]].round(3).to_string(index=False))

if __name__=="__main__":
    opts=argparse.ArgumentParser(description=__doc__)
    opts.add_argument("folder",type=Path)
    opts.add_argument("--features",type=Path,default=Path("features.tsv"))
    args=opts.parse_args()
    run(args.folder,args.features)
