"""Compare curated transcript intervals with one or more private clinical loss masks."""
from pathlib import Path
import csv,sys,json
features=json.load(open(sys.argv[1]))['ncbiRefSeq']
ids=['NM_000475.5','NM_025159.3','NM_000167.6']
masks=[tuple(map(int,line.split()[1:3])) for line in open(sys.argv[2]) if line.strip()]
with open('gene_status.tsv','w') as f:
    wr=csv.writer(f,delimiter='\t',lineterminator='\n')
    wr.writerow(['gene','transcript','exons','lost_exons_all_masks','retained_exons_all_masks'])
    for k in ids:
        r=next(v for v in features if v['name']==k)
        exons=list(zip(*[map(int,r[c].strip(',').split(',')) for c in ['exonStarts','exonEnds']]))
        if r['strand']=='-':exons.reverse()
        lost=[i for i,(a,b) in enumerate(exons,1) if all(x<=a and b<=y for x,y in masks)]
        retained=[i for i,(a,b) in enumerate(exons,1) if all(b<=x or y<=a for x,y in masks)]
        assert len(lost)+len(retained)==len(exons)
        wr.writerow([r['name2'],k,len(exons),','.join(map(str,lost)) or 'none',','.join(map(str,retained)) or 'none'])
