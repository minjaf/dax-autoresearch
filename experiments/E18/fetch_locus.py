"""Selective random access to sorted E-MTAB-15028 BGZF fragment files via HTTP ranges.
Download complete BGZF blocks covering a fixed public 1-Mb window plus a guard band.
"""
import csv, gzip, os, sys, time, struct, urllib.request as u
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from hashlib import sha256

BASE='https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/028/E-MTAB-15028/Files/'
PREFIX=b'\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00'
START,STOP=30_000_000,31_000_000

def readblocks(url,pos,stop):
    for trial in range(6):
        try:
            req=u.Request(url,headers={'Range':f'bytes={pos}-{stop-1}'})
            with u.urlopen(req,timeout=25) as r:
                if r.status!=206 or not r.headers['Content-Range'].startswith(f'bytes {pos}-{stop-1}/'):
                    raise OSError('Unexpected range response')
                data=r.read()
            if len(data)!=stop-pos: raise OSError('Truncated')
            break
        except Exception as exc:
            if trial==5:raise
            time.sleep(1+trial*.7)
    ix=data.find(PREFIX)
    if ix<0:raise ValueError('BGZF synchronization failed')
    pieces=[]
    while ix+18<len(data):
        assert data[ix:ix+16]==PREFIX
        size=1+struct.unpack_from('<H',data,ix+16)[0]
        if ix+size>len(data):break
        pieces.append(gzip.decompress(data[ix:ix+size]))
        ix+=size
    return b''.join(pieces).splitlines()[1:-1]

def fetch(row):
    sample=row['sid']
    out=Path(sample+'.locus.tsv.gz')
    if out.exists():return
    size=int(row['size'])
    url=BASE+sample+'_fragments.tsv.gz'
    low,high=0,size
    def ordering(row):
        chrom,x=row.split(b'\t')[:2]
        if chrom in (b'X',b'chrX'):return int(x)
        if chrom.replace(b'chr',b'').isdigit():return -1
        if chrom in (b'chrY',b'Y',b'chrM',b'MT',b'M') or b'_' in chrom:return 10**10
        raise ValueError(chrom)
    try:
        probes=[]
        while high-low>120000:
            mid=(low+high)//2
            rows=readblocks(url,mid,min(mid+65536,size))
            rec=rows[len(rows)//2]
            probes.append([mid,*[v.decode() for v in rec.split(b'\t')[:2]]])
            if ordering(rec)<START:low=mid
            else:high=mid
        left=max(0,low-100000)
        for n in [1500000,4000000,10000000]:
            rows=readblocks(url,left,min(left+n,size))
            if ordering(rows[0])<START and ordering(rows[-1])>STOP:break
        else:raise ValueError('Unbracketed interval')
        values=[r for r in rows if START<=ordering(r)<STOP]
        assert values and all(START<=ordering(r)<STOP for r in values)
        assert all(ordering(a)<=ordering(b) for a,b in zip(values,values[1:]))
        text=b'\n'.join(values)+b'\n'
        out.write_bytes(gzip.compress(text,mtime=0))
        print(sample,len(values),sha256(text).hexdigest(),len(probes),flush=True)
    except Exception as e: print(sample,'ERROR',str(e),probes[-3:],flush=True)
if __name__=='__main__':
    ids=list(csv.DictReader(open('donors.tsv'),delimiter='\t'))
    if sys.argv[1:]:ids=[r for r in ids if r['sid'] in sys.argv[1:]]
    with ThreadPoolExecutor(int(os.getenv('JOBS','4'))) as pool:list(pool.map(fetch,ids))
