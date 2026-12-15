"""Place 3 matched control windows per candidate without reference to accessibility."""
from pathlib import Path
import csv,json,sys
import numpy as np
d=Path(sys.argv[1])
seq=json.load(open(d/'hg38.dna.json'))
offset=seq['start']
dna=seq['dna'].upper()
mappability=np.load(d/'k50.npy')
def props(a,b):
    s=dna[a-offset:b-offset]
    return (s.count('G')+s.count('C'))/len(s),float(np.mean(mappability[a-offset:b-offset]))
def hits(r,s):return r[0]<s[1] and s[0]<r[1]
targets={r['id'][-6:]:tuple(int(r[q]) for q in ['hg38_span_start0','hg38_span_end0']) for r in csv.DictReader(open('../E18/orthology.tsv'),delimiter='\t')}
extra=['106675','106679','106680','106682']
# Public hepatocyte ABC element, nearby reporter leader and the TAB3-linked reporter.
blocks={int(r['block']):int(r['start0']) for r in csv.DictReader(open(sys.argv[2]),delimiter='\t')}
targets['B08']=(blocks[8]+2000,blocks[8]+2500)
targets['B11']=(blocks[11]+250,blocks[11]+500)
extra+=['B08','B11']
genes={'NR0B1':30309389,'GK':30653422,'TASL':30577765,'TAB3':30889253}
features={k:(x-500,x+500) for k,x in genes.items()}
occupied=list(targets.values())+list(features.values())
rows=[]
for name in extra:
    a,b=targets[name];w=b-a
    features[name]=(a,b);gc,mp=props(a,b)
    rows.append((name,0,w,gc,mp,0,0))
    candidates=[]
    for shift in range(-15000,15001,50):
        s,t=a+shift,b+shift
        if any(hits((s-100,t+100),q) for q in occupied):continue
        cg,mm=props(s,t)
        metric=abs(cg-gc)/.04+abs(mm-mp)/.04+abs(shift)/6000
        candidates.append((metric,shift,s,t,cg,mm))
    n=0
    for _,shift,s,t,cg,mm in sorted(candidates):
        if any(hits((s-100,t+100),q) for q in occupied):continue
        n+=1
        occupied.append((s,t));features[f'{name}_C{n}']=(s,t)
        rows.append((name,n,w,cg,mm,shift,abs(shift)))
        if n==3:break
    assert n==3
json.dump(features,open(d/'features.json','w'))
with open('window_qc.tsv','w') as out:
    f=csv.writer(out,delimiter='\t',lineterminator='\n')
    f.writerow('name control width_bp GC Umap50 shift_bp absolute_shift_bp'.split())
    f.writerows((k,i,w,round(gc,4),round(mp,4),s,t) for k,i,w,gc,mp,s,t in rows)
