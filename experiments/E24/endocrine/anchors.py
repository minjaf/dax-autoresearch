"""Sensitivity of testis steroidogenic marker contrasts to quantification depth."""
import pandas as pd
import numpy as np
import sys
from pathlib import Path
out=[]
for depth in ['p2000k','full']:
    d=pd.read_csv(Path(sys.argv[1])/depth/'gene_tpm.tsv',sep='\t',keep_default_na=False)
    m=d.set_index('name').filter(regex='_t$')
    wt=m.columns.str.startswith('c')
    assert sum(wt)==sum(~wt)==4
    for symbol in ('Insl3','Lhcgr','Hsd3b1','Sult1e1','Hsd17b3','Cyp17a1'):
        v=m.loc[symbol]
        assert v.ndim==1
        x=np.log2(1+v)
        out.append([depth,symbol,v[wt].mean(),v[~wt].mean(),x[~wt].mean()-x[wt].mean()])
pd.DataFrame(out,columns=['depth','symbol','mean_TPM_control','mean_TPM_carrier','delta_logTPM']).to_csv('anchors.tsv',sep='\t',index=False,float_format='%.6g')
