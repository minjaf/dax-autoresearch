"""Fetch selective public marker TSS windows using the same E18 BGZF block reader."""
import threading, requests, io
import time, sys, csv, gzip, os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'E18'))
import fetch_locus as fl
local=threading.local()
def quick(req,timeout=25):
    if not hasattr(local,'s'): local.s=requests.Session()
    r=local.s.get(req.full_url,headers=dict(req.header_items()),timeout=timeout,stream=True)
    if r.status_code!=206:r.raise_for_status();raise ValueError('No HTTP range')
    fh=io.BytesIO(r.content)
    fh.status=r.status_code;fh.headers=r.headers
    return fh
fl.u.urlopen=quick
genes={'SOX9':(17,72121019),'AMH':(19,2249322),'FOXL2':(3,138947136)}
def get(pair):
    row,gene=pair
    sid=row['sid']; path=Path(sid+'.'+gene+'.tsv.gz')
    if path.exists():return
    chrom,tss=genes[gene]
    start,end=tss-5000,tss+5000
    def key(rec):
        c,x=rec.split(b'\t')[:2]
        c=c.replace(b'chr',b'')
        i=int(c) if c.isdigit() else 23
        return i,int(x)
    url=fl.BASE+sid+'_fragments.tsv.gz'
    size=int(row['size'])
    low,high=0,size
    try:
        while high-low>140000:
            mid=(low+high)//2
            rows=fl.readblocks(url,mid,min(mid+65536,size))
            if key(rows[len(rows)//2])<(chrom,start):low=mid
            else:high=mid
        left=max(0,low-100000)
        for n in [400000,1100000]:
            rows=fl.readblocks(url,left,min(left+n,size))
            if key(rows[0])<(chrom,start) and key(rows[-1])>(chrom,end):break
        else:raise ValueError('Unbracketed')
        values=[r for r in rows if (chrom,start)<=key(r)<(chrom,end)]
        assert values and all(key(a)<=key(b) for a,b in zip(values,values[1:]))
        path.write_bytes(gzip.compress(b'\n'.join(values)+b'\n',mtime=0))
        print(sid,gene,len(values),flush=True)
    except Exception as e:print(sid,gene,'ERROR',str(e)[:70],flush=True)
if __name__=='__main__':
    early=[r for r in csv.DictReader(open('donors.tsv'),delimiter='\t') if r['stage'].startswith('CS')]
    early.sort(key=lambda r:(r['karyotype']!='XY',r['sid']))
    jobs=[(r,g) for r in early for g in genes]
    with ThreadPoolExecutor(int(os.environ.get('JOBS','7'))) as pool:list(pool.map(get,jobs))

