"""Per-donor reference accessibility summaries. Input is publicly sourced E-MTAB-15028 BGZF intervals."""
import csv, gzip, json, os, sys, statistics
from pathlib import Path
from collections import defaultdict
from quantify import quantify

def run(cache,panel):
    blocks={int(r['block']):(int(r['start0']),int(r['end0'])) for r in csv.DictReader(open(panel),delimiter='\t')}
    # NR0B1, GK, TASL and TAB3 TSSs, hg38 NCBI RefSeq curated transcript starts.
    bounds={g:(p-500,p+500) for g,p in {'NR0B1':30309389,'GK':30653422,'TASL':30577765,'TAB3':30889253}.items()}
    for i,(a,b) in blocks.items():bounds['block%02d'%i]=(a,b)
    for i,k in [(3,8500),(6,12750),(8,2000),(8,2250),(9,4250),(11,250),(14,6000)]:
        a=blocks[i][0]+k;bounds['B%02d_%d'%(i,k)]=(a,a+250)
    a=blocks[8][0]+2000
    bounds.update({'pair':(a,a+500),'prior':(a-500,a),'next':(a+500,a+1000),
                   'B08_ABC':(30835346,30835846)})
    for r in csv.DictReader(open('orthology.tsv'),delimiter='\t'):
        if r['reciprocal_bp']=='0':continue
        name=r['id'].split('_')[1]
        aa,bb=int(r['hg38_span_start0']),int(r['hg38_span_end0'])
        bounds[name]=(aa,bb)
        if name in ['106675','106679','106680']:
            bounds[name+'_left']=(2*aa-bb,aa)
            bounds[name+'_right']=(bb,2*bb-aa)
    fmt={k:('chrX',x,y) for k,(x,y) in bounds.items()}
    rows=list(csv.DictReader(open('donors.tsv'),delimiter='\t'))
    results=defaultdict(list)
    for r in rows:
        sid=r['sid'];data=cache/(sid+'.locus.tsv.gz')
        if not data.exists():continue
        # Public SDRF individual field pairs two CS22 technical libraries per donor.
        donor={'sa182':'sa172','sa183':'sa173'}.get(sid,sid)
        phase='early' if r['stage'].startswith('CS') else 'later'
        def records():
            for line in gzip.open(data,'rt'):
                c,x,y,bc,n,*_=line.split()
                yield ('chrX' if c=='X' else c,int(x),int(y),bc,int(n))
        rec=list(records());cnt=quantify(rec,fmt)
        # Check total unique records matched at promoter and focal intervals.
        for key in ['pair','NR0B1']:
            x,y=bounds[key]
            assert cnt[key][0]==sum(max(x,t[1])<min(y,t[2]) for t in rec)
        results[phase,r['karyotype'],donor].append((len(rec),cnt))
    out=[]
    for (ph,sex,donor),values in sorted(results.items()):
        total=sum(t[0] for t in values)
        for g,(x,y) in bounds.items():
            counts=[sum(t[1][g][i] for t in values) for i in range(3)]
            norm=counts[0]*1e6/((y-x)*total)
            out.append([ph,sex,donor,len(values),total,g,*counts,round(norm,4)])
    with open('gonad_donors.tsv','w') as f:
        cw=csv.writer(f,delimiter='\t',lineterminator='\n')
        cw.writerow('phase karyotype representative_library n_libraries local_fragments region overlap_fragment_count barcode_library_pairs endpoints relative_density'.split())
        cw.writerows(out)
    print('samples',sum(map(len,results.values())),'donors',len(results),'rows',len(out))

if __name__=='__main__':run(Path(sys.argv[1]),sys.argv[2])
