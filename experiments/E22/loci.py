"""Fixed mm10 gene spans, BAM record decoding and indexed byte ranges only."""
import gzip
from pathlib import Path
import struct

LOCI = {
    'Gk': ('chrX',85701936,85776819),
    'Nr0b1': ('chrX',86191763,86195947),
    '5430427O19Rik': ('chrX',85870353,85891499),
    'Tab3': ('chrX',85574021,85634469),
    'Sox9': ('chr11',112782223,112787760),
}


def bgzf(data):
    pos = 0
    while pos + 18 <= len(data):
        assert data[pos:pos+4] == b'\x1f\x8b\x08\x04'
        size = 1 + struct.unpack_from('<H',data,pos+16)[0]
        if pos+size > len(data):
            break
        yield pos, gzip.decompress(data[pos:pos+size])
        pos += size


def refs(data):
    buf = b''.join(block for _,block in bgzf(data))
    assert buf[:4]==b'BAM\1'
    j=8+struct.unpack_from('<I',buf,4)[0]
    count=struct.unpack_from('<i',buf,j)[0]
    j+=4
    out=[]
    for _ in range(count):
        n=struct.unpack_from('<i',buf,j)[0]
        j+=4
        out.append((buf[j:j+n-1].decode(),struct.unpack_from('<i',buf,j+n)[0]))
        j+=n+4
    assert dict(out)['chrX']==171031299
    return [name for name,_ in out]


def chunks(idx, rid, start, end):
    enabled={0}
    for off,shift in [(1,26),(9,23),(73,20),(585,17),(4681,14)]:
        enabled.update(range(off+(start>>shift),off+((end-1)>>shift)+1))
    assert idx[:4]==b'BAI\1'
    j=8
    candidates=[]
    for i in range(rid+1):
        nb=struct.unpack_from('<i',idx,j)[0]
        j+=4
        for _ in range(nb):
            b,n=struct.unpack_from('<Ii',idx,j)
            j+=8
            if i==rid and b in enabled:
                candidates.extend(struct.iter_unpack('<QQ',idx[j:j+16*n]))
            j+=16*n
        n=struct.unpack_from('<i',idx,j)[0]
        j+=4
        if i==rid:
            linear=struct.unpack_from(f'<{n}Q',idx,j)
        j+=8*n
    limit=linear[start>>14] if start>>14 < len(linear) else 0
    spans=[]
    for a,b in sorted(candidates):
        if b<=limit:
            continue
        a=max(a,limit)
        if spans and a<=spans[-1][1]:
            spans[-1]=(spans[-1][0],max(b,spans[-1][1]))
        else:
            spans.append((a,b))
    return spans


def records(fetch, spans):
    for a,b in spans:
        start=a>>16
        stop=b>>16
        assert stop-start < 100_000_000
        compressed=fetch(start,stop+65536)
        pieces=[]
        done=False
        for p,data in bgzf(compressed):
            offset=p+start
            lo=(a&65535) if offset==start else 0
            hi=(b&65535) if offset==stop else len(data)
            assert 0<=lo<=hi<=len(data)
            pieces.append(data[lo:hi])
            if offset==stop:
                done=True
                break
        assert done
        buf=b''.join(pieces)
        j=0
        while j<len(buf):
            n=struct.unpack_from('<i',buf,j)[0]
            j+=4
            assert n>=32 and j+n<=len(buf)
            yield buf[j:j+n]
            j+=n


def tags(buf,pos):
    scalar={'A':'c','c':'b','C':'B','s':'h','S':'H','i':'i','I':'I','f':'f','d':'d'}
    while pos<len(buf):
        key=buf[pos:pos+2].decode()
        typ=chr(buf[pos+2])
        pos+=3
        if typ in ('Z','H'):
            end=buf.index(b'\0',pos)
            val=buf[pos:end].decode()
            pos=end+1
        elif typ=='B':
            size=struct.calcsize('<'+scalar[chr(buf[pos])])
            num=struct.unpack_from('<i',buf,pos+1)[0]
            pos+=5+size*num
            continue
        else:
            fmt='<'+scalar[typ]
            val=struct.unpack_from(fmt,buf,pos)[0]
            pos+=struct.calcsize(fmt)
        if key in ('NH','GN','UB','CB','GX'):
            yield key,val


def sam_rows(gene,fetch,header,index):
    chrom,left,right=LOCI[gene]
    rid=refs(header).index(chrom)
    spans=chunks(index,rid,left,right)
    for record in records(fetch,spans):
        ref,pos,name_len,mapq,_,nc,flag,lseq=struct.unpack_from('<iiBBHHHi',record)
        if ref!=rid or pos>=right or flag & 0x904:
            continue
        j=32+name_len
        cigar=[]
        end=pos
        hit=False
        for n, in struct.iter_unpack('<I',record[j:j+4*nc]):
            op='MIDNSHP=XB'[n&15]
            length=n>>4
            cigar.append(str(length)+op)
            if op in 'M=X' and end<right and end+length>left:
                hit=True
            if op in 'MDN=X':
                end+=length
        if not hit:
            continue
        k=j+4*nc+(lseq+1)//2+lseq
        t=dict(tags(record,k))
        aux=[f"{key}:{'i' if key=='NH' else 'Z'}:{v}" for key,v in t.items()]
        yield '\t'.join(map(str,['*',flag,chrom,pos+1,mapq,''.join(cigar),'*',0,0,'*','*']+aux))
