"""Inspect targeted founder reads. Input directory contains original mm39 amplicon BAMs and refs/."""
from pathlib import Path
from collections import defaultdict, Counter
import csv,gzip,sys
import pysam

src=Path(sys.argv[1])
def lift(p):
    with gzip.open(src/'refs/mm39ToMm10.over.chain.gz','rt') as f:
        active=False
        for line in f:
            w=line.split()
            if not w: continue
            if w[0]=='chain':
                active=(w[2]==w[7]=='chrX' and w[4]==w[9]=='+' and int(w[5])<=p<int(w[6]))
                if active: a,b=int(w[5]),int(w[10])
                continue
            if active:
                n=int(w[0])
                if a < p < a+n:return p-a+b
                if len(w)==3:a+=n+int(w[1]);b+=n+int(w[2])
    raise ValueError('Boundary is not interior to a positive-strand block')

with open('junctions.tsv','w') as out:
    wr=csv.writer(out,delimiter='\t',lineterminator='\n')
    wr.writerow('assay split_ends mode_split_ends mode_qnames strand_relation mm39_left_end mm39_right_boundary mm10_left_end mm10_right_boundary modal_query_excess_bp'.split())
    for key,name in [('del2','deletion'),('inv2','inversion'),('RB2','right_locus')]:
        groups=defaultdict(list)
        with pysam.AlignmentFile(src/'mouse'/(key+'_paired.sorted.bam')) as bam:
            assert bam.get_reference_length('chrX')==169476592
            for r in bam:
                if (not r.is_unmapped and not r.is_secondary and r.mapping_quality>=30
                    and r.reference_name=='chrX' and 84000000<r.reference_start<86000000):
                    groups[r.query_name,r.is_read1].append(r)
        hits=defaultdict(list)
        for (q,read1),records in groups.items():
            if len(records)!=2:continue
            a,b=sorted(records,key=lambda r:r.reference_start)
            if b.reference_start-a.reference_start<=100000:continue
            same=a.is_reverse==b.is_reverse
            # Test left-end to right-start (deletion) and end to end (opposite strands).
            pair=(a.reference_end,b.reference_start if same else b.reference_end,same)
            hits[pair].append((q,a.query_alignment_length+b.query_alignment_length-a.infer_read_length()))
        if hits:
            (x,y,same),grp=max(hits.items(), key=lambda kv:len(kv[1]))
            wr.writerow([name,sum(map(len,hits.values())),len(grp),len({q for q,v in grp}),
                         'same' if same else 'opposite',x,y,lift(x),lift(y),Counter(v for q,v in grp).most_common(1)[0][0]])
            if key=='del2': assert (lift(x),lift(y))==(85715059,86073758)
        else:wr.writerow([name,0,0,0]+['NA']*6)
