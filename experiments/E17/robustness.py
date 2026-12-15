"""Unique-barcode, lineage-marker, sex-marker and ATAC endpoint checks for 106675."""
from collections import Counter
import csv
import gzip
from summarise import LIBS, Y, classify, write


def run(lib):
    frag = Counter()
    cut = Counter()
    with gzip.open(lib+'.local.gz','rt') as src:
        for line in src:
            _,left,right,bc,*_ = line.split()
            a,b = int(left),int(right)
            if a < 85828350 and b > 85827994:
                frag[bc] += 1
                cut[bc] += int(85827994 <= a < 85828350 or 85827994 <= b-1 < 85828350)
    modes = ['main','XY_marker','no_Amh','no_Ptgds','no_Cyp26b1']
    stat = {m:[Counter(),Counter()] for m in modes}
    with open(lib+'.reduced.tsv') as src:
        for row in csv.DictReader(src, delimiter='\t'):
            bc = row.pop('barcode')
            d = {g:int(x) for g,x in row.items()}
            if not (1000 < d['umi'] < 25000 and d['mito'] < d['umi']/4
                    and 1000 < d['atac'] < 100000):
                continue
            for m in modes:
                if m=='XY_marker' and (sum(d[g] for g in Y)<2 or d['Xist']>0):
                    continue
                current = d if not m.startswith('no_') else dict(d, **{m[3:]:0})
                support = classify(current)=='testis_support'
                c = stat[m][int(support)]
                c['nuclei'] += 1
                c['peak_counts'] += d['atac']
                c['carriers'] += int(frag[bc]>0)
                c['frags'] += frag[bc]
                c['endpoints'] += cut[bc]
                for g in ['umi','Nr0b1','Sox9','Gk','Wnt4']:
                    c[g] += d[g]
    for m,(b,a) in stat.items():
        out = dict(pool=lib, gate=m)
        for key in ['nuclei','peak_counts','carriers','frags','endpoints']:
            out[key+'_support'] = a[key]
            out[key+'_rest'] = b[key]
        for g in ['Nr0b1','Sox9','Gk','Wnt4']:
            out[g] = round(1e6*a[g]/a['umi'],3) if a['umi'] else 'NA'
        for key,denom in [('carriers','nuclei'),('endpoints','peak_counts'),('frags','peak_counts')]:
            out[key+'_ratio'] = (round(a[key]*b[denom]/(a[denom]*b[key]),3)
                                  if a[denom] and b[key] else 'NA')
        yield out


if __name__ == '__main__':
    write('robustness', [row for pool in LIBS if '-M-' in pool for row in run(pool)])
