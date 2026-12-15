"""Context-independent CTCF candidate count, not an insulation or occupancy test."""
import json,sys
from pathlib import Path
from hdma import download,save,overlaps
d=Path(sys.argv[1])
p=d/'encRegTfbsClustered.json'
download('https://api.genome.ucsc.edu/getData/track?genome=hg38;track=encRegTfbsClustered;chrom=chrX;start=30100000;end=31100000',p)
records=[(r['chromStart'],r['chromEnd'],int(r['sourceCount'])) for r in json.load(open(p))['encRegTfbsClustered'] if r['name']=='CTCF']
masks=[tuple(map(int,l.split()[1:3])) for l in open(sys.argv[2]) if l.strip()]
out=[]
for i in (1,50,100):
    results=[]
    for x,y in masks:
        hits=[(a,b,n) for a,b,n in records if n>=i]
        results.append(sum(x<=a and b<=y for a,b,n in hits))
    assert len(set(results))==1
    out.append([i,len(hits),results[0]])
save('ctcf.tsv','min_source_count chrX_reference_window fully_lost',out)
