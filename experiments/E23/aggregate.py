"""Pool fixed-margin expectations across strata, and test donor and local-control sensitivity."""
from pathlib import Path
import pandas as pd
import numpy as np
import sys
df=pd.read_csv(Path(sys.argv[1])/'barcode_counts.tsv',sep='\t')
assert df.library.nunique()==26 and df.donor.nunique()==24
assert (df.observed<=df.n_anchor).all() and (df.observed<=df.n_region).all()
df['feature']=df.region.str.split('_').str[0]
df['neg']=df.region.str.contains('_C')
genes=['NR0B1','GK','TASL','TAB3']
key=['stage','sex','depth','feature','anchor']
rows=[]
for k,sub in df.groupby(key):
    q=sub[~sub.neg]
    donor=q.groupby('donor')[['observed','expected']].sum()
    ob,ex=q.observed.sum(),q.expected.sum()
    co,ce=sub.loc[sub.neg,'observed'].sum(),sub.loc[sub.neg,'expected'].sum()
    omitted=(ob-donor.observed+.5)/(ex-donor.expected+.5)
    ratio=(ob+.5)/(ex+.5)
    rows.append([*k,len(q),len(donor),q.universe.sum(),q.n_region.sum(),q.n_anchor.sum(),ob,ex,ratio,
                 (donor.observed>donor.expected).sum(),omitted.min(),omitted.max(),co,ce,(co+.5)/(ce+.5) if ce else np.nan])
agg=pd.DataFrame(rows,columns=key+' libraries donors barcodes region_barcodes anchor_barcodes O E ratio positive_donors loo_min loo_max ctrl_O ctrl_E ctrl_ratio'.split())
for name,part in [('promoters',agg[agg.anchor.isin(genes)]),('markers',agg[~agg.anchor.isin(genes)])]:
    part.to_csv(name+'.tsv',sep='\t',index=False,na_rep='NA',float_format='%.5g')
# Compare endpoint accessibility without assuming an anchor or pooling donor replicates as distinct humans.
s=df[df.anchor.eq('NR0B1')].groupby(['stage','sex','depth','donor','feature','neg']).n_region.sum().unstack('neg')
s.columns=['case_window','three_reference_windows']
s['ratio']=(s.case_window+.5)/(s.three_reference_windows/3+.5)
s['beats_mean']=s.ratio>1
out=s.groupby(level=['stage','sex','depth','feature']).agg(donors=('ratio','size'),median_endpoint_ratio=('ratio','median'),higher_than_local_average=('beats_mean','sum'))
out.reset_index().to_csv('matched.tsv',sep='\t',index=False,float_format='%.5g')
# Aggregate over sex separately to avoid letting stage or sex determine raw coverage overlap.
sel=df[(df.stage=='early')&(~df.neg)&(df.depth==5)&df.anchor.isin(genes)]
print(sel.groupby(['feature','anchor'])[['observed','expected']].sum().round(1))
