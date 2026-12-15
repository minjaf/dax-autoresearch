"""Independent barcode sex markers and marker-concordant RNA sensitivity."""
from collections import Counter, defaultdict
import csv
from summarise import classify, write, LIBS, TARGETS, Y


def run():
    diagnostics, estimates = [], []
    for lib in LIBS:
        groups = defaultdict(Counter)
        flags = Counter()
        sex = lib.split('-')[1]
        with open(lib+'.reduced.tsv') as f:
            for row in csv.DictReader(f, delimiter='\t'):
                row.pop('barcode')
                d = {g:int(x) for g,x in row.items()}
                if not (1000 < d['umi'] < 25000 and d['mito'] < d['umi']/4
                        and 1000 < d['atac'] < 100000):
                    continue
                y = sum(d[g] for g in Y)
                x = d['Xist']
                tag = ('XX_like' if x >= 2 and y == 0 else
                       'XY_like' if y >= 2 and x == 0 else
                       'mixed' if x >= 2 and y >= 2 else
                       'other')
                flags[tag] += 1
                if tag != {'F':'XX_like','M':'XY_like'}[sex]:
                    continue
                for state in ['all',classify(d)]:
                    c = groups[state]
                    c['n'] += 1
                    for g in TARGETS + ['umi']:
                        c[g] += d[g]
        diagnostics.append(dict(pool=lib, total=sum(flags.values()),
            **{k: flags[k] for k in ['XX_like','XY_like','mixed','other']}))
        for state,c in sorted(groups.items()):
            estimates.append(dict(pool=lib, state=state, nuclei=c['n'],
                umi=c['umi'], **{g:round(c[g]*1e6/c['umi'],3) for g in TARGETS}))
    write('barcode_check', diagnostics)
    write('sensitivity', estimates)


if __name__ == '__main__':
    run()
