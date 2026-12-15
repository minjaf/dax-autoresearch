"""Library-local barcode coincidences using depth strata. Release aggregate statistics only."""
import csv, json, gzip, sys, os
from pathlib import Path
from collections import Counter,defaultdict
from stratify import barcode_expected

base=Path(sys.argv[1])
windows=json.load(open(base/'features.json'))
genes=['NR0B1','GK','TASL','TAB3']
regions=[k for k in windows if k not in genes]
markers={'SOX9':72121019,'AMH':2249322,'FOXL2':138947136}
donor_map={'sa182':'sa172','sa183':'sa173'}

def stratum(v):return v if v<20 else 20+(v-20)//5

def coincidence(a,b,sizes,a_s,b_s):
    e=var=0.
    for depth,n in sizes.items():
        x=a_s[depth];y=b_s[depth]
        e+=x*y/n
        if n>1:var+=x*y*(n-x)*(n-y)/(n*n*(n-1))
    return len(a&b),e,var

def read(path):
    for line in gzip.open(path,'rt'):
        c,x,y,bc,*_=line.split()
        x,y=int(x),int(y)
        if 0<y-x<=1000:yield x,y,bc

def count(row):
    sid=row['sid'];stage='early' if row['stage'].startswith('CS') else 'later'
    group=[stage,row['karyotype'],donor_map.get(sid,sid),sid]
    depth=Counter();pools=defaultdict(set)
    # One vote per barcode with at least one endpoint in the window. The
    # independent depth proxy excludes fragments touching any selected window.
    for x,y,bar in read(base/(sid+'.locus.tsv.gz')):
        inside=False
        for k,(a,b) in windows.items():
            if a<y and b>x:
                inside=True
                if a<=x<b or a<=y-1<b:pools[k].add(bar)
        if not inside:depth[bar]+=1
    for g,t in markers.items():
        path=base/(sid+'.'+g+'.tsv.gz')
        if path.exists():
            pools[g]={b for x,y,b in read(path) if t-1000<=x<t+1000 or t-1000<=y-1<t+1000}
    if 'SOX9' in pools and 'AMH' in pools:
        pools['both_markers']=pools['SOX9']&pools['AMH']
    anchors=genes+[g for g in [*markers,'both_markers'] if g in pools]
    for thresh in [5,12]:
        ids={b for b in depth if depth[b]>=thresh}
        sets={g:pools[g]&ids for g in set(genes+regions+anchors)}
        groups=Counter(stratum(depth[b]) for b in ids)
        hist={g:Counter(stratum(depth[b]) for b in v) for g,v in sets.items()}
        features=regions+genes
        for feature in features:
            a=sets[feature]
            for anchor in anchors:
                if feature in genes and anchor in genes:continue
                b=sets[anchor]
                o,e,v=coincidence(a,b,groups,hist[feature],hist[anchor])
                if feature=='106679' and anchor in ['NR0B1','SOX9']:
                    obs,expected,var=barcode_expected(ids,a,b,depth)
                    assert o==obs and abs(expected-e)<1e-8 and abs(var-v)<1e-8
                yield group+[thresh,len(ids),feature,anchor,len(a),len(b),o,round(e,6),round(v,6)]
if __name__=='__main__':
    with open('barcode_counts.tsv','w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow('stage sex donor library depth universe region anchor n_region n_anchor observed expected variance'.split())
        for row in csv.DictReader(open(base/'donors.tsv'),delimiter='\t'):w.writerows(count(row))
    
