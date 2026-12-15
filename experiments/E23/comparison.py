"""Compare WT human distances with mouse E14 displacement. Patient coordinates omitted."""
import pandas as pd
import json,sys
w=json.load(open(sys.argv[1]))
mouse=pd.read_csv('../E14/atac.tsv',sep='\t')
reg=pd.read_csv('../E18/annotations.tsv',sep='\t').set_index('region')
rows=[]
for _,r in mouse.iterrows():
    key=r.id.split('_')[1]
    if key not in w:continue
    mid=sum(w[key])/2
    for human,mus in [('NR0B1','Nr0b1'),('GK','Gk'),('TASL','Tasl'),('TAB3',None)]:
        a,b=w[human]
        rows.append((key,human,abs(mid-(a+b)/2),reg.loc[r.id,'status_across_masks'],
                    r.long_founder,r.short, r[mus+'_wt'] if mus else None,r[mus+'_short'] if mus else None))
pd.DataFrame(rows,columns='feature gene human_WT_distance_bp human_feature_status long_feature_status short_segment mouse_WT_distance_bp mouse_short_distance_bp'.split()).to_csv('geometry.tsv',sep='\t',index=False,float_format='%.1f',na_rep='NA')
