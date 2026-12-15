"""Descriptive public reference audit. The unit of comparison is a gonad pool."""
from collections import Counter, defaultdict
import csv
import gzip
from pathlib import Path
import sys
from fragments import LIBS

Y = 'Ddx3y Eif2s3y Kdm5d Uty'.split()
TARGETS = 'Nr0b1 Gk Sox9 Wnt4 Tbp'.split()
PANELS = {
    'testis_support': 'Amh Dhh Fgf9 Sox8 Ptgds Cyp26b1',
    'ovary_support': 'Foxl2 Bmp2 Irx3 Irx5 Fst Runx1',
    'germ': 'Ddx4 Dazl Pou5f1 Tfap2c Nanog Dppa3',
    'steroidogenic': 'Insl3 Star Hsd3b1 Cyp11a1 Cyp17a1',
    'interstitial': 'Pdgfra Tcf21 Col1a1 Dcn Nr2f2 Col3a1',
    'endothelial': 'Pecam1 Cdh5 Kdr Emcn Cldn5',
    'epithelial': 'Krt8 Krt18 Krt19 Pax2 Pax8',
}
PANELS = {k: v.split() for k,v in PANELS.items()}
CORE = 'Gata4 Wt1 Nr5a1 Emx2 Lhx9'.split()
SUPPLEMENT_CELLS = dict(zip(LIBS, [
    20000, 10008, 8080, 4960, 18696, 4949, 14897, 5864, 1555, 6369, 2040, 6597]))
assert not set(TARGETS).intersection(set(CORE).union(*PANELS.values()))


def classify(d):
    hits = {k: sum(d[g] > 0 for g in gs) for k,gs in PANELS.items()}
    high = max(hits.values())
    labels = [k for k in hits if hits[k] == high]
    core = sum(d[g] > 0 for g in CORE)
    if high >= 2 and len(labels) == 1:
        if labels[0].endswith('support') and not core:
            return 'other'
        return labels[0]
    if high <= 1 and core >= 2 and (d['Lhx9'] or d['Emx2']):
        return 'precursor_like'
    return 'other'


def write(name, rows):
    with open(name + '.tsv','w') as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def file_qc(lib):
    counts, positive = Counter(), Counter()
    cells, groups = {}, defaultdict(Counter)
    n = 0
    with open(lib+'.reduced.tsv') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            bc = row.pop('barcode')
            d = {k: int(v) for k,v in row.items()}
            n += 1
            for g in ['Xist']+Y:
                counts[g] += d[g]
                positive[g] += d[g] > 0
            counts['umi'] += d['umi']
            if not (1000 < d['umi'] < 25000 and d['mito'] < d['umi'] / 4
                    and 1000 < d['atac'] < 100000):
                continue
            label = classify(d)
            cells[bc] = label
            for state in ['all',label]:
                c = groups[state]
                c['n'] += 1
                for g in TARGETS + ['umi','atac','Amh','Foxl2','Dazl','Lhx9','Sry','Stra8','Nanos2']:
                    c[g] += d[g]
                    c[g+'_positive'] += d[g] > 0
    audit = dict(pool=lib, barcodes=n, supplement=SUPPLEMENT_CELLS[lib], kept=len(cells))
    audit.update({g: round(1e6*counts[g]/counts['umi'],3) for g in ['Xist'] + Y})
    audit['Y_supported'] = sum(positive[g] >= 20 for g in Y)
    audit['sex_qc'] = ('M' if audit['Y_supported'] >= 3 and sum(audit[g] for g in Y) > 4*audit['Xist']
                       else 'F' if audit['Y_supported'] < 2 and audit['Xist'] > 4*sum(audit[g] for g in Y)
                       else '?')
    return audit, cells, groups


def count_intervals(lib, cells, intervals):
    path = Path(lib+'.local.gz')
    if not path.exists():
        return {}, False
    hits = defaultdict(Counter)
    with gzip.open(path,'rt') as f:
        for line in f:
            _,start,end,bc,*_ = line.split()
            if bc not in cells:
                continue
            a,b = int(start),int(end)
            for label in ['all',cells[bc]]:
                hits[label]['local'] += 1
                for key,left,right in intervals:
                    if a < right and b > left:
                        hits[label][key] += 1
    if hits['all']['local'] < 10:
        raise ValueError('No usable overlap with RNA barcodes')
    return hits, True


def run(bed):
    with open(bed) as f:
        intervals = [(r['id'].split('_')[-1], int(r['start0']), int(r['end']))
                     for r in csv.DictReader(f, delimiter='\t')]
    audits, expression, access = [], [], []
    for lib in LIBS:
        audit, cells, groups = file_qc(lib)
        hits, valid = count_intervals(lib, cells, intervals)
        audits.append(audit)
        for label,c in sorted(groups.items()):
            base = dict(pool=lib, state=label, nuclei=c['n'], umi=c['umi'], peak_counts=c['atac'])
            row = dict(base)
            for g in TARGETS + ['Amh','Foxl2','Dazl','Lhx9','Sry','Stra8','Nanos2']:
                row[g] = round(1e6*c[g]/c['umi'],3)
                row[g+'_detected'] = c[g+'_positive']
            expression.append(row)
            a = dict(base, local=hits[label]['local'] if valid else 'NA')
            a.update({key:hits[label][key] if valid else 'NA' for key,_,_ in intervals})
            access.append(a)
    write('sex_qc',audits)
    write('rna',expression)
    write('fragments',access)
    print('Finished',len(audits),'pools',flush=True)


if __name__ == '__main__':
    run(sys.argv[1])
