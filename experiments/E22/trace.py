"""Assess traces for shared CB+UB, coordinates and barcode filtering. Keep output private."""
import gzip
import csv
import sys
import json
from pathlib import Path
from collections import Counter
from pools import labels


def extract(folder):
    molecules={}
    with gzip.open(folder/'Gk.sam.gz','rt') as f:
        for line in f:
            fields=line.strip().split('\t')
            tags={tag[:2]:tag[5:] for tag in fields[11:]}
            if tags.get('GN')!='Gk' or 'CB' not in tags or 'UB' not in tags:
                continue
            pair=(tags['CB'],tags['UB'])
            if tags.get('NH')=='1' and int(fields[4])>=30:
                molecules.setdefault(pair,set()).add((fields[3],fields[5]))
    return molecules


def trace(folder,others,obs):
    strict=extract(folder)
    wanted={bc for bc,umi in strict}
    with (folder/'barcodeTranslate.hex.txt').open() as f:
        mapping={}
        for line in f:
            key,cell=line.split()
            if key in wanted:
                mapping[key]=cell
    called={}
    with (folder/'filter_matrix/selected.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            called[r['barcode']]=int(r['Gk'])
    cnt=Counter()
    strict_cells=set()
    for pair,reads in strict.items():
        cell=mapping.get(pair[0])
        # Position in SAM is one based. Test the observed start under both long models.
        if all(85715333 <= int(pos)-1 < 86073758 for pos,_ in reads):
            cnt['all_starts_inside_both_long_models']+=1
        cnt['unique_bead_umi']+=1
        cnt['linked']+=cell is not None
        cnt['in_called']+=cell in called
        cnt['in_retained']+=cell in obs
        cnt['same_CB_UB_as_WT']+=any(pair in sample for sample in others)
        cnt['same_CB_UB_position_cigar_as_WT']+=any(bool(sample.get(pair,set()) & reads) for sample in others)
        if cell:
            strict_cells.add(cell)
    cnt['called_Gk_positive_matching_strict']=sum(g>0 and bc in strict_cells for bc,g in called.items())
    cnt['retained_Gk_positive_matching_strict']=sum(g>0 and bc in strict_cells and bc in obs for bc,g in called.items())
    return cnt


if __name__=='__main__':
    obs=labels(sys.argv[1])
    folders=list(map(Path,sys.argv[2:]))
    controls=[extract(p) for p in folders[2:]]
    total=Counter()
    for p in folders[:2]:
        total.update(trace(p,controls,obs[p.name]))
    print(json.dumps(dict(total)))
