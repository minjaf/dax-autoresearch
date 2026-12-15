"""Use single-occurrence genomic windows. A boundary seed requires >=10 bases on each side."""
import sys,pickle,gzip
from collections import defaultdict
from prepare import union

MATCHED='Zfp648 Shisa2 Ly6g6e Fut1 Zfp750 Defb10 Gm4861'.split()
HIGH='Gpx5 Cst11'.split()
SPERM='Prm1 Prm2 Tnp1 Tnp2 Odf1 Smcp Gapdhs'.split()
PANEL=['Nr0b1']+MATCHED+HIGH+SPERM

def windows(seq,start,stop,kind,raw0=0):
    for x in range(start,stop-30):
        yield x,seq[x-raw0:x-raw0+31],kind

def getref(genome,spans):
    # Stream FASTA line by line. Keep only chromosomes needed for candidate windows.
    chrom=None
    with gzip.open(genome,'rb') as f:
        for line in f:
            if line.startswith(b'>'):
                if chrom in spans:yield chrom,b''.join(lines).decode().upper()
                chrom=line[1:].split()[0].decode()
                lines=[]
            elif chrom in spans:lines.append(line.strip())
        if chrom in spans:yield chrom,b''.join(lines).decode().upper()

def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]

def main(genome):
    with open('ann.pickle','rb') as f:meta,genes,all_exons=pickle.load(f)
    spans=defaultdict(list)
    for g in PANEL:spans[meta[g][0]].append(g)
    seen=set()
    for chrom,sequence in getref(genome,spans):
        for g in spans[chrom]:
            _,strand,lo,hi=meta[g]
            seen.add(g)
            xons=union([x for l in all_exons[g].values() for x in l])
            def emit(s,pos,label):
                if len(s)==31 and set(s)<=set('ACGT'):
                    print(s if strand=='+' else rc(s),g,label,chrom,pos+1,sep='\t')
            for a,b in xons:
                for p,s,k in windows(sequence,a,b,'E'):emit(s,p,k)
            for (_,a),(b,_) in zip(xons,xons[1:]):
                for p,s,k in windows(sequence,a,b,'I'):emit(s,p,k)
                for boundary,label in [(a,'L'),(b,'R')]:
                    if b-a>=21:
                        for off in range(10,22):
                            p=boundary-off
                            emit(sequence[p:p+31],p,label)
            junctions=set()
            for transcript in all_exons[g].values():
                ordered=sorted(transcript)
                for (lo1,a),(b,hi2) in zip(ordered,ordered[1:]):
                    for off in range(10,22):
                        if a-lo1>=off and hi2-b>=31-off:
                            junctions.add(sequence[a-off:a]+sequence[b:b+31-off])
            for s in junctions:emit(s,-1,'J')
            if g=='Nr0b1':
                for a,b,k in [(lo-3000,lo,'A'),(hi,hi+3000,'B'),(lo-20000,lo-3000,'F'),(hi+3000,hi+20000,'F')]:
                    overlaps=[(x,y) for x,y,n in genes[chrom] if x<b and y>a and n!=g]
                    for p,s,_ in windows(sequence,a,b,k):
                        if not any(x<p+31 and y>p for x,y in overlaps):emit(s,p,k)
            print(g,chrom,strand,hi-lo,len(xons),file=sys.stderr)
    assert set(PANEL)==seen
if __name__=='__main__':main(sys.argv[1])
