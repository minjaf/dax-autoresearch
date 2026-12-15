"""Boundary-sensitive reference profiles. Keep fine-grained profiles off the public release."""
import gzip,sys,csv,collections
from pathlib import Path
cache=Path(sys.argv[1])
targets={r['id'][-6:]:tuple(int(r[k]) for k in ['hg38_span_start0','hg38_span_end0']) for r in csv.DictReader(open('orthology.tsv'),delimiter='\t')}
# Derive 100-bp end profiles near the projected E14 edge, anchored only to orthology.
a,b=targets['106680']
start=(a//100-20)*100
for row in csv.DictReader(open('donors.tsv'),delimiter='\t'):
    path=cache/(row['sid']+'.locus.tsv.gz')
    if not path.exists():continue
    n=0;bins=collections.Counter()
    for s in gzip.open(path,'rt'):
        c,x,y,*_=s.split();n+=1
        for p in (int(x),int(y)-1):bins[(p-start)//100]+=1
    print(row['sid'],n,start,','.join(str(bins[i]) for i in range(50)),sep='\t')
