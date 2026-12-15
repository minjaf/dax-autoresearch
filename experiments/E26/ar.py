"""Map fixed windows to mm9 and compare AR ChIP peaks across two caput studies."""
import requests, gzip, pandas as pd, numpy as np, collections
from pathlib import Path

def ensure(url):
    p=Path(url.split('/')[-1])
    if not p.exists():
        r=requests.get(url,timeout=60)
        r.raise_for_status()
        p.write_bytes(r.content)
    return p
chain=ensure('https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/mm10ToMm9.over.chain.gz')
wt9=ensure('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE51nnn/GSE51106/suppl/GSE51106_WT_AR_vs_IgG_macs2_homer_ovl_peaks.bed.gz')
wt10=next(Path().glob('GSE121151_*WT-Cap.bed.gz'))
ki10=next(Path().glob('GSE121151_*ArKI-Cap.bed.gz'))
df=pd.read_csv('atac.tsv',sep='\t')
def bed(p):
    with gzip.open(p,'rt') as f:
        return np.array([tuple(map(int,row[1:3])) for row in map(str.split,f) if row and row[0] in ('chrX','X')])
a,b,c=bed(wt9),bed(wt10),bed(ki10)
def gap(peaks,x,y):
    d=np.maximum(peaks[:,0]-y,x-peaks[:,1])
    l,r=peaks[d.argmin()]
    return (int(max(0,d.min())),int(l),int(r))
def map9():
    z=collections.defaultdict(set)
    active=False
    for s in gzip.open(chain,'rt'):
        w=s.split()
        if not w: continue
        if w[0]=='chain':
            active=w[2]==w[7]=='chrX' and int(w[5])<86220000 and int(w[6])>85690000
            if active:
                src,dst=int(w[5]),int(w[10])
                strand,size=w[9],int(w[8])
            continue
        if active:
            n=int(w[0])
            for x in range(max(src,85690000),min(src+n,86220000)):
                y=dst+x-src
                z[x].add(y if strand=='+' else size-y-1)
            src+=n
            dst+=n
            if len(w)>1: src+=int(w[1]);dst+=int(w[2])
    return z

mapping=map9()
results=[]
print('X peaks',len(a),len(b),len(c))
for _,item in df.iterrows():
    l,r=item.start0,item.end
    matches=[next(iter(mapping[x])) for x in range(l,r) if len(mapping[x])==1]
    assert len(matches)>.97*(r-l) and max(matches)-min(matches)<(r-l)*1.05
    p,q=min(matches),max(matches)+1
    results.append([item.id,p,q,len(matches),*gap(a,p,q),*gap(b,l,r),*gap(c,l,r)])
ans=pd.DataFrame(results,columns=['interval','mm9_start','mm9_end','mm9_unique_bp']+
    [s+t for s in ['wt9','wt10','ki10'] for t in ['_gap','_start','_end']])
ans.to_csv('ar.tsv',sep='\t',index=False)
print(ans.to_csv(sep='\t',index=False))

