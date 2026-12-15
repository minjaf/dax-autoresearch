"""Filter E16 unique words to constitutive coding sequence and suppress near-paralog matches."""
from collections import defaultdict
import gzip
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd
from seeds import fasta

gtf, fasta_path, features, unique, out=map(Path,sys.argv[1:])
features=pd.read_csv(features,sep="\t",header=None,names=["tx","gene","symbol","type"],keep_default_na=False)
coding=features[features.symbol.isin(["Gk","Nr0b1"]) & (features.type=="protein_coding")]
related=features[features.symbol.isin(["Gk2","Gykl1"])]
assert coding.symbol.value_counts().to_dict()=={"Gk":4,"Nr0b1":1}
assert set(related.symbol)=={"Gk2","Gykl1"}
target=set(coding.tx)
exons,cds=defaultdict(list),defaultdict(list)
with gzip.open(gtf,"rt") as f:
    for line in f:
        if 'gene_name "Gk";' not in line and 'gene_name "Nr0b1";' not in line:
            continue
        fields=line.strip().split("\t")
        if fields[2] not in ("exon","CDS"):continue
        tx=re.search('transcript_id "([^"]+)"',fields[8]).group(1)
        if tx not in target:continue
        ann=exons if fields[2]=="exon" else cds
        ann[tx].append((int(fields[3]),int(fields[4]),fields[6]))
extract=set(related.tx)|target
seqs={tx:seq for tx,seq in fasta(fasta_path) if tx in extract}
assert set(seqs)==extract
words={}
for tx in target:
    reverse=exons[tx][0][2]=="-"
    pos=[]
    for a,b,_ in sorted(exons[tx],reverse=reverse):
        pos.extend(range(b,a-1,-1) if reverse else range(a,b+1))
    is_coding={p for a,b,_ in cds[tx] for p in range(a,b+1)}
    assert len(pos)==len(seqs[tx]) and is_coding.issubset(pos)
    offsets=[i for i,p in enumerate(pos) if p in is_coding]
    assert len(offsets)==max(offsets)-min(offsets)+1
    seq=seqs[tx][min(offsets):max(offsets)+1]
    words[tx]={seq[i:i+31] for i in range(len(seq)-30)}
common={s:set.intersection(*(words[tx] for tx in f.tx)) for s,f in coding.groupby("symbol")}
# Include both orientations of every Gk2 and Gykl1 transcript. Keep a word only
# when all related 31-mers differ at three or more positions.
rev=str.maketrans("ACGT","TGCA")
others=np.vstack([np.lib.stride_tricks.sliding_window_view(np.frombuffer(seq.encode(),dtype="u1"),31)
                  for tx in related.tx for seq in [seqs[tx],seqs[tx][::-1].translate(rev)]])
kept=[]
for gene,collection in sorted(common.items()):
    seqs_list=sorted(collection)
    good=[]
    for i in range(0,len(seqs_list),32):
        block=seqs_list[i:i+32]
        queries=np.frombuffer("".join(block).encode(),dtype="u1").reshape(-1,31)
        distances=np.count_nonzero(queries[:,None,:]!=others[None,:,:],axis=2)
        good.extend(s for s,n in zip(block,distances.min(axis=1)) if n>=3)
    kept.extend(good)
    print(gene,"constitutive CDS words",len(collection),"after paralog filter",len(good))
u=pd.read_csv(unique,sep="\t",header=None)
m=u[u[0].isin(kept) & u[1].isin(common)]
assert set(m[1])==set(common)
print(m.groupby([1,2]).size())
m.to_csv(out,sep="\t",header=False,index=False)
