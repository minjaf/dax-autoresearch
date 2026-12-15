import pandas as pd
import sys
d=pd.read_csv(sys.argv[1],sep='\t')
assert d.library.nunique()==10 and d.donor.nunique()==8
rows=[]
for key,v in d.groupby(['sex','subset','region','anchor']):
    a=v.groupby('donor')[['O','E']].sum()
    o,e=a.sum()
    loo=(o-a.O+.5)/(e-a.E+.5)
    rows.append([*key,len(a),v.n.sum(),v.n_region.sum(),v.n_anchor.sum(),int(o),e,(o+.5)/(e+.5),sum(a.O>a.E),loo.min(),loo.max()])
pd.DataFrame(rows,columns='sex marker_set region anchor donors eligible_barcodes region_barcodes anchor_barcodes O E ratio positive loo_min loo_max'.split()).to_csv('within_marker.tsv',sep='\t',index=False,float_format='%.5g')
