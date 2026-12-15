"""Count the filtered coding 31-mers with E16's fragment program."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import pandas as pd
from quantify import SAMPLES
import os
degraded = os.environ["DEGRADED_ADRENAL"]
assert degraded in SAMPLES and degraded.startswith("c") and degraded.endswith("_ad")


def run(root,sample):
    info=json.loads((root/sample/"validated.json").read_text())
    out=root/sample/"coding_support.tsv"
    if out.exists():return
    tmp=out.with_suffix(".tmp")
    with tmp.open("w") as f:
        subprocess.run(["./unique","count","coding.tsv",f"fastq/{sample}_1.fq.gz",
                        f"fastq/{sample}_2.fq.gz",str(info["prefix"])],stdout=f,check=True)
    data=pd.read_csv(tmp,sep="\t")
    assert set(data.gene)=={"Gk","Nr0b1"}
    assert (data.groupby("gene").pairs.sum()==info["n_processed"]).all()
    tmp.rename(out)
    print(sample,flush=True)


def report(root):
    all_rows=pd.concat([pd.read_csv(root/s/"coding_support.tsv",sep="\t").assign(sample=s)
                        for s in SAMPLES],ignore_index=True)
    all_rows.to_csv(root/"coding_fragments.tsv",sep="\t",index=False)
    counts=all_rows.groupby(["gene","sample"],as_index=False).sum(numeric_only=True)
    output=[]
    for tissue in ["ep","t","ad","ad_excluding_degraded"]:
        sel=counts[counts["sample"].str.endswith("_"+tissue.split("_")[0])]
        if tissue=="ad_excluding_degraded":sel=sel[sel["sample"]!=degraded]
        for gene,g in sel.groupby("gene"):
            inv=g["sample"].str.startswith("d")
            for metric in ["any","both","junction"]:
                cpm=1e6*g[metric]/g.pairs
                a,b=cpm[~inv].to_numpy(),cpm[inv].to_numpy()
                output.append(dict(tissue=tissue,gene=gene,threshold=metric,
                   ctrl=g.loc[~inv,metric].sum(),carrier=g.loc[inv,metric].sum(),
                   ctrl_mean_cpm=a.mean(),carrier_mean_cpm=b.mean(),
                   higher=(b[:,None]>a).sum(),lower=(b[:,None]<a).sum()))
    result=pd.DataFrame(output)
    result.to_csv(root/"coding_groups.tsv",sep="\t",index=False)
    print(result.round(4).to_string(index=False))


if __name__=="__main__":
    opts=argparse.ArgumentParser(description=__doc__)
    opts.add_argument("root",type=Path)
    opts.add_argument("--workers",type=int,default=4)
    args=opts.parse_args()
    with ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(lambda sample:run(args.root,sample), SAMPLES))
    report(args.root)
