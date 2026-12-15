"""Donor-level medians, within-locus depth normalization and sensitivity endpoints."""
import pandas as pd
import numpy as np
q=pd.read_csv('gonad_donors.tsv',sep='\t')
u=q.groupby(['phase','karyotype','region'])
s=u.agg(donors=('representative_library','size'),median_fragments=('overlap_fragment_count','median'),median_relative_density=('relative_density','median'),median_insertions=('endpoints','median'),median_barcode_libraries=('barcode_library_pairs','median'),donors_at_least_3=('overlap_fragment_count',lambda v:(v>=3).sum())).reset_index()
s.to_csv('gonad_summary.tsv',index=False,sep='\t',float_format='%.5g')
for (p,k),v in q.groupby(['phase','karyotype']):
    a=v.pivot(index='representative_library',columns='region',values='relative_density')
    print(p,k,len(a),a[['NR0B1','GK','TASL','TAB3','prior','pair','next','B08_ABC']].median().round(2).to_dict())
    print('median DAX-peak densities',a.filter(regex='^B[0-9]').median().round(2).to_dict())
    print('ranked',a.filter(regex='^block').median().sort_values(ascending=False).head(5).round(2).to_dict())
    print('pair > both flanks',((a.pair>a.prior)&(a.pair>a.next)).sum())
