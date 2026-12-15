"""Compare full processing against the private sample-level transcription of historical values."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd


def read(root,key):
    df=pd.read_csv(root/f"{key}.tsv",sep="\t", index_col=0, keep_default_na=False)
    return df.loc[~df.name.duplicated(keep=False)].set_index("name")


root=Path(sys.argv[1])
reported=pd.read_csv(sys.argv[2],sep="\t",index_col="sample")
tpm=read(root,"gene_tpm")
estimated=read(root,"gene_counts")
evidence=pd.read_csv(root/"exact_fragments.tsv",sep="\t")
direct=evidence.loc[evidence.gene=="Nr0b1"].groupby("sample")["any"].sum()
records=[]
for col in reported.columns:
    symbol=col.split("_")[0]
    for sample,value in reported[col].dropna().items():
        measurements={"TPM": tpm.loc[symbol,sample]} if col.endswith("_TPM") else {
            "estimated_fragments": estimated.loc[symbol,sample], "exact_fragments":direct.loc[sample]}
        for scale,reanalysis in measurements.items():
            records.append(dict(tissue=sample.split("_")[1],group=sample[0],
                                gene=symbol, scale=scale, original=value, reanalysis=reanalysis,
                                abs_log_error=abs(np.log2(value+1)-np.log2(reanalysis+1))))
r=pd.DataFrame(records)
summary=(r.groupby(["tissue","group","gene","scale"])
         .agg(n=("original","size"), original_mean=("original","mean"),
              reanalysis_mean=("reanalysis","mean"), max_abs_log_error=("abs_log_error","max")))
summary.to_csv(root/"historical_aggregate.tsv",sep="\t")
print(summary.round(4).to_string())
