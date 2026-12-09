"""Summaries of independent reference validation and animal-level expression effects."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

root=Path(sys.argv[1])
def read(name):
    return pd.read_csv(root/(name+".tsv"),sep="\t")
def save(frame,name):
    frame.to_csv(root/(name+".tsv"),sep="\t",index=False,float_format="%.6g")

cf=read("reference_confusions")
re=[] 
for unit,rows in cf.groupby("unit"):
    for label in sorted(rows.author_lineage.unique()):
        truth=rows[rows.author_lineage==label]
        called=rows[rows.assigned==label]
        correct=truth[truth.assigned==label].cells.sum()
        re.append((unit,label,truth.cells.sum(),called.cells.sum(),correct,
                   correct/truth.cells.sum(),correct/called.cells.sum() if called.cells.sum() else np.nan,
                   truth[truth.assigned=="uncertain"].cells.sum()/truth.cells.sum()))
save(pd.DataFrame(re,columns=["unit","lineage","reference_cells","called_cells","correct","recall","precision","uncertain_fraction"]),"reference_lineages")
m=read("held_out_expression")
effects=[]
for (label,gene),rows in m.groupby(["lineage","gene"]):
    if rows.animal.nunique()!=4:
        continue
    for measure in ("mean_cp10k","fraction_detected"):
        c=rows.loc[rows.group=="control",measure].to_numpy()
        d=rows.loc[rows.group=="deletion",measure].to_numpy()
        delta=d.mean()-c.mean()
        pairs=(d[:,None]-c[None,:]).ravel()
        loo=[d.mean()-v for v in c]+[v-c.mean() for v in d]
        effects.append((label,gene,measure,c.mean(),d.mean(),delta,pairs.min(),pairs.max(),min(loo),max(loo)))
save(pd.DataFrame(effects,columns=["lineage","gene","measure","control_mean","deletion_mean","delta","min_pair_delta","max_pair_delta","min_leave_one_mouse_out","max_leave_one_mouse_out"]),"held_out_reproducibility")
