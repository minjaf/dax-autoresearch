"""Intersect reciprocal base blocks with native human HDMA loci."""
from hdma import *
from collections import defaultdict
import sys
cache=Path(sys.argv[1])
blocks=defaultdict(list)
for r in csv.DictReader(open('sequence_blocks.tsv'),delimiter='\t'):
    blocks[r['id']].append((int(r['human_start0']),int(r['human_end0'])))
summary=[]
for f in sorted(cache.glob('*_ABC_threshold0.013.longrange.sorted.gz')):
    k=f.name.split('_ABC')[0]
    if k not in ['Adrenal_c0','Adrenal_c1','Adrenal_c2','Adrenal_c3','Liver_c1','Liver_c3','Liver_c4','Liver_c6']:continue
    abc=parse_abc(f)
    peaks=[tuple(map(int,v.split()[1:3])) for v in gzip.open(cache/(k+'__peaks_bpnet.narrowPeak.gz'),'rt') if v.startswith('chrX\t')]
    for ident,intervals in blocks.items():
        linked=sorted({gene for gene,mode,element,score,x in abc if any(overlaps(element,r) for r in intervals)})
        peaks_count=sum(any(overlaps(p,r) for r in intervals) for p in peaks)
        summary.append([k,ident,peaks_count,','.join(linked) or 'none'])
save('ortholog_contexts.tsv','cluster interval n_peaks ABC_genes',summary)
