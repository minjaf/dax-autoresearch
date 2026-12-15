"""Cross-species review of E14 mm10 peaks by exact ungapped alignment and reciprocal bases."""
import csv, gzip, sys, re, collections
from pathlib import Path
from hdma import save, overlaps, parse_abc

def chains(path,targets):
    """Build per-base map for only queried positions. Keep gaps, duplicates and chains distinct."""
    low=min(targets); high=max(targets)
    bins={x//10000 for x in targets}
    maps=collections.defaultdict(set)
    with gzip.open(path,'rt') as stream:
        active=False
        for line in stream:
            if line.startswith('chain '):
                parts=line.split()
                active=(parts[2]=='chrX' and int(parts[5])<=high and int(parts[6])>low and parts[4]=='+')
                if active:
                    a=int(parts[5]);b=int(parts[10]);n=int(parts[8]);strand=parts[9];chrom=parts[7]
                continue
            if not active or len(line)<2:continue
            w=line.split()
            if not w:continue
            count=int(w[0])
            if a<=high and a+count>low and any(i in bins for i in range(a//10000,(a+count)//10000+1)):
                for i in range(max(low,a),min(a+count,high+1)):
                    if i in targets:
                        offset=b+i-a
                        maps[i].add((chrom,offset if strand=='+' else n-1-offset,strand))
            if len(w)==3:
                a+=count+int(w[1]);b+=count+int(w[2])
    return maps

def run(d):
    raw={r['id']:(int(r['start0']),int(r['end'])) for r in csv.DictReader(open('../E14/atac.tsv'),delimiter='\t')}
    fwd=chains(d/'mm10ToHg38.over.chain.gz',{x for a,b in raw.values() for x in range(a,b)})
    back=chains(d/'hg38ToMm10.over.chain.gz',{q for s in fwd.values() for c,q,t in s if c=='chrX'})
    o=[];blocks=[]
    for name,(a,b) in raw.items():
        maps={x:(c,q,t) for x in range(a,b) if len(fwd[x])==1 for c,q,t in fwd[x] if c=='chrX'}
        rec={x:(q,t) for x,(c,q,t) in maps.items() if back[q]=={('chrX',x,t)}}
        segments=[]
        for x,(q,t) in sorted(rec.items()):
            if segments and x==segments[-1][1] and t==segments[-1][4] and q==(segments[-1][3] if t=='+' else segments[-1][2]-1):
                segments[-1][1]+=1
                if t=='+':segments[-1][3]+=1
                else: segments[-1][2]-=1
            else:segments.append([x,x+1,q,q+1,t])
        blocks.extend([[name]+s for s in segments])
        o.append([name,b-a,len(maps),len(rec),round(len(rec)/(b-a),3),len(segments),
                  min([s[2] for s in segments],default='NA'),max([s[3] for s in segments],default='NA'),
                  ''.join(sorted({s[4] for s in segments})) or 'NA'])
    save('orthology.tsv','id mm10_bp unique_to_chrX_bp reciprocal_bp reciprocal_fraction blocks hg38_span_start0 hg38_span_end0 strand',o)
    save('sequence_blocks.tsv','id mouse_start0 mouse_end0 human_start0 human_end0 strand',blocks)

if __name__=='__main__':run(Path(sys.argv[1]))
