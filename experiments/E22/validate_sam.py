"""Independent gene and mapping checks. Write results only inside private sample folders."""
from collections import Counter
from pathlib import Path
import gzip
import json
import sys
from loci import LOCI


class Summary:
    def __init__(self):
        self.count = Counter()
        self.pairs = set()
        self.strict = set()
        self.spliced = set()

    def add(self, assigned, nh, mapq, cb, ub, cigar):
        self.count['span_reads'] += 1
        if not assigned:
            self.count['nonmatching'] += 1
            return
        self.count['assigned'] += 1
        self.count['NH1'] += nh == 1
        self.count['NH1_q30'] += nh == 1 and mapq >= 30
        self.count['NH_gt1'] += nh is not None and nh > 1
        if not cb or not ub or cb in ('-','*') or ub in ('-','*'):
            self.count['missing_tags'] += 1
            return
        pair = cb, ub
        self.pairs.add(pair)
        if nh == 1 and mapq >= 30:
            self.strict.add(pair)
            if 'N' in cigar:
                self.spliced.add(pair)

    def results(self):
        return dict(self.count, pairs=len(self.pairs), strict=len(self.strict),
                    spliced=len(self.spliced), positive=len({cb for cb,ub in self.strict}))


def audit(path):
    result = {}
    wanted=set()
    for target in LOCI:
        f=path/(target+'.sam.gz')
        if not f.exists():
            continue
        with gzip.open(f,'rt') as src:
            for line in src:
                for word in line.rstrip().split('\t')[11:]:
                    if word.startswith('CB:Z:'):
                        wanted.add(word[5:])
    bridge=path/'barcodeTranslate.hex.txt'
    translation={}
    if bridge.exists():
        with bridge.open() as inp:
            for line in inp:
                tag,cell=line.split()
                if tag in wanted:
                    if tag in translation:
                        assert translation[tag]==cell
                    translation[tag]=cell
    with gzip.open(path/'filter_matrix/barcodes.tsv.gz','rt') as f:
        selected={bc.strip() for bc in f}
    for target in LOCI:
        f=path/(target+'.sam.gz')
        if not f.exists():
            continue
        groups={k:Summary() for k in ['all_beads','translated','called','uncalled','unlinked']}
        with gzip.open(f,'rt') as src:
            for line in src:
                if not line or line.startswith('@'):
                    continue
                fields=line.rstrip('\n').split('\t')
                assert len(fields)>=11
                flag,mapq=int(fields[1]),int(fields[4])
                if flag & (0x4 | 0x100 | 0x800):
                    continue
                tags={}
                for tag in fields[11:]:
                    parts=tag.split(':',2)
                    if len(parts)==3:
                        tags[parts[0]]=(parts[1],parts[2])
                gene=tags.get('GN',(None,None))[1]
                nh=int(tags['NH'][1]) if tags.get('NH',(None,))[0]=='i' else None
                cb=tags.get('CB',(None,None))[1]
                ub=tags.get('UB',(None,None))[1]
                cell=translation.get(cb)
                assigned=gene==target or (target=='5430427O19Rik' and gene=='Tasl')
                groups['all_beads'].add(assigned,nh,mapq,cb,ub,fields[5])
                if cell:
                    groups['translated'].add(assigned,nh,mapq,cell,ub,fields[5])
                    k='called' if cell in selected else 'uncalled'
                    groups[k].add(assigned,nh,mapq,cell,ub,fields[5])
                else:
                    groups['unlinked'].add(assigned,nh,mapq,cb,ub,fields[5])
        result[target]={k:v.results() for k,v in groups.items() if bridge.exists() or k=='all_beads'}
    return result


if __name__=='__main__':
    for sample in sys.argv[1:]:
        path=Path(sample)
        out=audit(path)
        (path/'alignments.json').write_text(json.dumps(out))
        for g in out:
            if g=='Gk':
                print(sample,g,out[g]['all_beads'],out[g].get('called'),flush=True)
