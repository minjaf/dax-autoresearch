"""Intersections of human development atlas peaks and WT ABC assignments.
Case mask and reporter coordinates remain local. Inputs are BED-style hg38 chrX.
"""
import argparse, csv, gzip, hashlib, json, re, urllib.request
from pathlib import Path
hub='https://human-dev-multiome-atlas.s3.amazonaws.com/tracks/HDMA_trackhub.json'

def download(url,file):
    if not file.exists():
        with urllib.request.urlopen(url,timeout=90) as r:
            data=r.read()
        file.write_bytes(data)
    return hashlib.sha256(file.read_bytes()).hexdigest()

def overlaps(a,b):return a[0]<b[1] and b[0]<a[1]

def regions(panel):
    full={int(r['block']):(int(r['start0']),int(r['end0'])) for r in csv.DictReader(open(panel),delimiter='\t')}
    assert sorted(full)==list(range(1,15))
    windows={f"B{int(r['block']):02d}_{r['offset']}":(full[int(r['block'])][0]+int(r['offset']),full[int(r['block'])][0]+int(r['offset'])+250)
             for r in csv.DictReader(open('../E13/reporter_windows.tsv'),delimiter='\t')}
    return full,windows

def parse_abc(path):
    # ABC hub includes other targets, the promoter itself and many genomic spans.
    # Keep only chrX assignments anchored to the locus genes.
    pairs=[]
    with gzip.open(path,'rt') as f:
        for line in f:
            if not line.startswith('chrX\t'):continue
            chrom,x,y,other,anno,*_=line.strip().split('\t')
            gene,mode=anno.split('|')[:2]
            if gene not in {'GK','TAB3','CXorf21','TASL','NR0B1'}:continue
            m=re.match(r'chrX:(\d+)-(\d+),(.+)',other)
            if not m:continue
            a,b,score=m.groups()
            pairs.append((gene,mode,(int(a),int(b)),float(score),int(x)))
    return pairs

def save(path,cols,rows):
    with open(path,'w') as f:
        cw=csv.writer(f,delimiter='\t',lineterminator='\n')
        cw.writerow(cols.split());cw.writerows(rows)

def analysis(cache,panel,mask):
    cache.mkdir(exist_ok=True,parents=True)
    download(hub,cache/'hub.json')
    full,windows=regions(panel)
    left,right=mask
    assert all((b<=right and a>=left) or a>=right for a,b in full.values())
    b08=full[8]
    pair=(b08[0]+2000,b08[0]+2500)
    groups={};sources=[];scores=[];evidence=[]
    for entry in json.load(open(cache/'hub.json')):
        if not any(t in entry['name'] for t in ['adrenal cortex','hepatocyte']):continue
        if 'Peaks' not in entry['name'] and 'ABC Loops' not in entry['name']:continue
        url=entry['url'];path=cache/url.rsplit('/',1)[-1]
        sha=download(url,path)
        key=entry['name'].split(':')[0]
        groups.setdefault(key,{})['peaks' if 'Peaks' in entry['name'] else 'abc']=path
        sources.append((key,url,sha))
    assert len(groups)==8
    for key,data in groups.items():
        links=parse_abc(data['abc'])
        peaks=[]
        with gzip.open(data['peaks'],'rt') as f:
            for s in f:
                if s.startswith('chrX\t'):
                    w=s.split()
                    peaks.append((int(w[1]),int(w[2])))
        hits=[r for r in links if r[0]=='NR0B1']
        b08hits=[r for r in hits if overlaps(r[2],b08)]
        ge=lambda gene: sum(overlaps(r[2],b08) and r[0]==gene for r in links)
        peakn=lambda region:sum(overlaps(p,region) for p in peaks)
        scores.append((key,len(hits),sum(overlaps(r[2],mask) for r in hits),
                       sum(overlaps(r[2],pair) for r in hits),len(b08hits),
                       sum(overlaps(r[2],b08) and r[0] in ('CXorf21','TASL') for r in links),ge('TAB3'),
                       max((r[3] for r in b08hits),default='NA'),
                       peakn(b08),peakn(pair),peakn((30308889,30309889)),peakn((30652922,30653922)),
                       max((int(abs(sum(r[2])/2-r[4])) for r in hits), default='NA')))
        for label,region in windows.items():
            genes=sorted({r[0] for r in links if overlaps(region,r[2])})
            evidence.append((key,label,peakn(region),','.join(genes) or 'none'))
    save('atlas.tsv','cluster NR0B1_links from_lost from_hot_pair from_block08 block08_TASL block08_TAB3 block08_NR0B1_score peaks_block08 peaks_hot_pair peaks_NR0B1_TSS peaks_GK_TSS farthest_NR0B1_center_bp',scores)
    save('reporter_overlap.tsv','cluster reporter_window overlapping_peaks ABC_genes',evidence)
    save('atlas_sources.tsv','cluster url sha256',sources)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('cache',type=Path);p.add_argument('panel');p.add_argument('mask',help='Private single-line BED')
    a=p.parse_args()
    analysis(a.cache,a.panel,tuple(map(int,open(a.mask).readline().split()[1:3])))
