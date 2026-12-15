"""Verify pair totals from the vendor clean-read table against Kallisto and E09 QC."""
import json
import sys
from pathlib import Path
import pandas as pd
from quantify import SAMPLES

root=Path(sys.argv[1])
vendor=pd.read_csv(sys.argv[2],sep="\t",index_col=0).loc[SAMPLES]
qc=pd.read_csv(root/"qc.tsv",sep="\t",index_col="sample").loc[SAMPLES]
assert len(vendor)==len(qc)==23
for sample in SAMPLES:
    info=json.loads((root/sample/"validated.json").read_text())
    assert info["strand"]=="rf" and info["prefix"]==0
    assert vendor.loc[sample,"Read Length"]=="PE100"
    assert info["n_processed"]==vendor.loc[sample,"Clean Reads"]==qc.loc[sample,"pairs"]
assert qc.pairs.sum()==547559141
print("All 23 libraries matched their vendor PE100 totals.")
print("Pairs:",qc.pairs.sum(),"range:",qc.pairs.min(),qc.pairs.max())
