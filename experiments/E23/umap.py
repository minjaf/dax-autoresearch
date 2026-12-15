"""Read only the locus from the public Umap k50 bigWig via UCSC BBI R-tree HTTP ranges."""
import struct,urllib.request as u,zlib
from pathlib import Path
import numpy as np
import sys
url='https://bismap.hoffmanlab.org/trackhub/hg38/k50.Umap.MultiTrackMappability.bw'
cache=Path(sys.argv[1])
def read(a,n):
    file=cache/f'umap_{a}_{n}'
    if not file.exists():
        with u.urlopen(u.Request(url,headers={'Range':f'bytes={a}-{a+n-1}'}),timeout=45) as r:
            assert r.status==206 and r.headers['Content-Range'].startswith(f'bytes {a}-')
            data=r.read()
            assert len(data)==n
            file.write_bytes(data)
    return file.read_bytes()
h=read(0,65536)
magic,v,levels,tree,raw,index=struct.unpack_from('<IHHQQQ',h)
assert magic==0x888FFC26
_,_,keylen,vlen,nchrom,_=struct.unpack_from('<IIIIQQ',h,tree)
leaf,_,n=struct.unpack_from('<BBH',h,tree+32)
assert leaf==1 and n==nchrom and vlen==8
lookup={}
for i in range(n):
    rec=tree+36+i*(keylen+vlen)
    lookup[h[rec:rec+keylen].strip(b'\0').decode()]=struct.unpack_from('<II',h,rec+keylen)
chrom=lookup['chrX'][0];a,b=30000000,31000000
def scan(pos):
    buf=read(pos,16384)
    leaf,_,n=struct.unpack_from('<BBH',buf)
    for i in range(n):
        off=4+(32 if leaf else 24)*i
        c,x,t,y,ptr=struct.unpack_from('<IIIIQ',buf,off)
        if (c,x)>=(chrom,b) or (t,y)<=(chrom,a):continue
        if leaf:yield ptr,struct.unpack_from('<Q',buf,off+24)[0]
        else:yield from scan(ptr)
segments=list(scan(index+48))
start=min(off for off,size in segments)
stop=max(off+size for off,size in segments)
assert 0<stop-start<5000000
buf=read(start,stop-start)
arr=np.zeros(b-a,dtype='f')
for off,size in segments:
    data=zlib.decompress(buf[off-start:off-start+size])
    c,s,e,step,span,kind,_,items=struct.unpack_from('<IIIIIBBH',data)
    assert c==chrom and kind==3 and span==step==1 and e-s==items
    lo=max(a,s);hi=min(b,e)
    if lo<hi:arr[lo-a:hi-a]=np.frombuffer(data,dtype='<f4',offset=24,count=items)[lo-s:hi-s]
assert 0.25<arr.mean()<=1.01 and arr.min()>=0 and arr.max()<=1.001
np.save(cache/'k50.npy',arr)
print(len(segments),stop-start,arr.mean())
