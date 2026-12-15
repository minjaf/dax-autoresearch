"""Check reference cCRE annotations and the placement of clinical mask boundaries privately."""
from hdma import save, download, overlaps
from pathlib import Path
import json, csv,sys,collections
def main(cache,masks):
    url='https://api.genome.ucsc.edu/getData/track?genome=hg38;track=encodeCcreCombined;chrom=chrX;start=30100000;end=31100000'
    raw=cache/'encodeCcreCombined.json'
    download(url,raw)
    ccres=json.load(open(raw))['encodeCcreCombined']
    clinical=[tuple(map(int,line.split()[1:3])) for line in open(masks) if line.strip()]
    spans=collections.defaultdict(list)
    for r in csv.DictReader(open('sequence_blocks.tsv'),delimiter='\t'):
        spans[r['id']].append((int(r['human_start0']),int(r['human_end0'])))
    spans['B08_hepatic_ABC']=[(30835346,30835846)]
    rows=[]
    for name,seg in spans.items():
        labels=sorted({v['name']+'_'+v['ccre'] for v in ccres if any(overlaps((v['chromStart'],v['chromEnd']),s) for s in seg)})
        status='retained' if not any(overlaps(m,s) for s in seg for m in clinical) else 'lost' if all(a<=x and y<=b for a,b in clinical for x,y in seg) else 'uncertain'
        rows.append((name,status,'|'.join(labels) or 'none'))
    save('annotations.tsv','region status_across_masks cCRE_registry',rows)
if __name__=='__main__':main(Path(sys.argv[1]),sys.argv[2])
