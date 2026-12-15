"""Published summary geometry, mm10 chrX zero-based half-open. Run from E13."""
import csv
from pathlib import Path
from itertools import product

def overlap(a,b,c,d):
    return max(0,min(b,d)-max(a,c))

def write(path, columns, rows):
    with open(path, "w") as out:
        wr=csv.writer(out, delimiter="\t", lineterminator="\n")
        wr.writerow(columns.split())
        wr.writerows(rows)

genes={
    'Gk_M25_span': (85701936,85776819),
    'Tasl_M25': (85870353,85891499),
    'Tasl_NM_001163539.1': (85870272,85891499),
    'Tasl_XM_011247682.2': (85776967,85889655),
    'Tasl_XM_011247682.2_CDS': (85887829,85888726),
    'Samt3_NM_028554.3': (86044198,86047313),
    'Gm14762_NR_152196.1': (85826660,85836348),
    'Nr0b1_M25': (86191763,86195947),
}
# Boundaries A/B, B/C, C/D, D/E and E/F in the short reconstruction.
u,v,w,x,y=85784511,85785433,85789140,85790463,86073760
short_del=[(u,v),(w,x)]
short_inv=[(v,w),(x,y)]
junction=(85715059,86073758)
design=(85715334,86075537)
m25=list(csv.DictReader(open('../E03/transcript_tss.tsv'), delimiter='\t'))
gk_tss={int(r['TSS0']) for r in m25 if r['symbol']=='Gk'}
target=genes['Nr0b1_M25'][0]
peaks=[(int(p['peak_start0']),int(p['peak_end0'])) for p in
       csv.DictReader(open('../E03/locus_atac.tsv'), delimiter='\t')]
assert len(peaks)==5 and len(gk_tss)==8
assert sum(b-a for a,b in short_del)==2245
assert sum(b-a for a,b in short_del+short_inv)==y-u

def transform(a,b,deleted,inverted):
    if any(overlap(a,b,c,d) for c,d in deleted):
        return None
    # Reflect inside each inverted block separately, then account for upstream losses.
    for c,d in inverted:
        if c<=a and b<=d:
            a,b=c+d-b,c+d-a
            break
        assert not overlap(a,b,c,d), 'feature straddles orientation boundary'
    k=sum(d-c for c,d in deleted if d<=a)
    return a-k,b-k

def classify(a,b,deleted,inverted):
    loss=sum(overlap(a,b,c,d) for c,d in deleted)
    inv=sum(overlap(a,b,c,d) for c,d in inverted)
    if loss==b-a:return 'lost'
    if loss or (inv and inv < b-a): return 'spans_break'
    return 'reversed' if inv else 'retained'

rows=[];gen=[];summ=[]
models=[('WT',[],[]),('Long_design',[design],[]),('Long_founder',[junction],[]),
        ('Short',short_del,short_inv)]
for name,deleted,inv in models:
    t=transform(target,target+1,deleted,inv)[0]
    ds=sum(d-c for c,d in deleted)
    summ.append((name,ds,sum(d-c for c,d in inv),sum(not transform(z,z+1,deleted,inv) for z in gk_tss)))
    for i,(a,b) in enumerate(peaks,1):
        xy=transform(a,b,deleted,inv)
        distance=abs(sum(xy)/2-t) if xy else 'NA'
        rows.append((name,'P'+str(i),a,b,classify(a,b,deleted,inv),distance))
    for gene,(a,b) in genes.items():
        gen.append((name,gene,a,b,classify(a,b,deleted,inv),sum(overlap(a,b,c,d) for c,d in deleted)))
    # Geometry checks for empirical and planned boundaries.
    if name.startswith('Long'):
        assert [classify(a,b,deleted,inv) for a,b in peaks]==['lost']*3+['retained']*2
        assert summ[-1][-1]==6

for dl,dr in product((-2500,2500), repeat=2):
    deleted=[(design[0]+dl,design[1]+dr)]
    assert [classify(a,b,deleted,[]) for a,b in peaks]==['lost']*3+['retained']*2
    assert all(classify(a,b,deleted,[])==classify(a,b,[junction],[]) for a,b in genes.values())
    summ.append((f'Long_design_{dl:+}_{dr:+}',deleted[0][1]-deleted[0][0],0,
                 sum(not transform(z,z+1,deleted,[]) for z in gk_tss)))

write('peak_geometry.tsv','model peak start0 end0 state abs_distance_to_Nr0b1_TSS_bp',rows)
write('genes.tsv','model feature start0 end0 state span_bp_lost',gen)
write('geometry_checks.tsv','model deleted_bp inverted_bp Gk_TSS_lost_of_8',summ)
