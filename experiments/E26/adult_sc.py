"""Check for rare Nr0b1-positive barcodes and overlapping source libraries, no cell-level tests."""
from pathlib import Path
from collections import Counter
import numpy as np
import gzip,pandas as pd
def load(key):
    genes='Gyk Gk Nr0b1 Dax1 Pax8 Sox9 Lcn8 Lcn9 Gpx5 Wnt9b Krt8 Amh Prm1'.split()
    with gzip.open(next(Path().glob('GSE'+key+'_*tsv.gz')),'rt') as f:
        cells=f.readline().strip().replace('"','').split('\t')
        print(key,len(cells),Counter(x.split('.')[0] for x in cells))
        total=np.zeros(len(cells),dtype=np.int64)
        detect=np.zeros_like(total)
        selected={}
        for l in f:
            name,v=l.split('\t',1)
            name=name.replace('"','')
            x=np.fromstring(v,dtype=np.int32,sep='\t')
            assert len(x)==len(cells) and x.min()>=0
            total+=x
            detect+=x>0
            if name in genes:
                assert name not in selected
                selected[name]=x
    print('features present',key,list(selected))
    return pd.DataFrame(dict(tag=[i.split('.')[0] for i in cells],bc=[i.split('.')[-1] for i in cells],total=total,detect=detect,**selected))

d={k:load(k) for k in ['151998','159713']}
groups=[]
for key,tab in d.items():
    for tag,u in tab.groupby('tag'):
        other=d['151998']
        overlap=0
        common=0
        rho=np.nan
        if key=='159713':
            v=other[other.tag==tag.split('_')[0]]
            overlap=len(u.merge(v,on=['bc','total','detect']))
            m=u.merge(v,on="bc")
            common=len(m)
            if common>=20:rho=m.total_x.corr(m.total_y,method='spearman')
        for cut in (0,500):
            z=u[u.detect>=cut]
            a=[key,tag,overlap,common,rho,cut,len(z),int(z.total.sum())]
            for gene in ('Nr0b1','Gyk','Gk','Gpx5','Sox9'):
                a+=[int((z[gene]>0).sum()),int(z[gene].sum())] if gene in z else [None,None]
            groups.append(a)
t=pd.DataFrame(groups,columns=['series','sample','match151998','shared_bc','depth_rho','min_genes','barcodes','UMI']+[g+v for g in ['Nr0b1','Gyk','Gk','Gpx5','Sox9'] for v in ['_cells','_UMI']])
t.to_csv('sc_check.tsv',sep='\t',index=False,na_rep='NA',float_format='%.5g')
print(t[t.min_genes==500].to_string(index=False))
