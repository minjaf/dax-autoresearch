"""Consistency checks on the published per-pool aggregates, Python standard library."""
from csv import DictReader
from fragments import LIBS


def read(file):
    with open(file+'.tsv') as src:
        return list(DictReader(src,delimiter='\t'))


audit = read('sex_qc')
assert len(audit)==12 and set(r['pool'] for r in audit)==set(LIBS)
assert sum(int(r['barcodes']) for r in audit)==104015
assert sum(int(r['kept']) for r in audit)==77719
assert sum(r['barcodes'] != r['supplement'] for r in audit)==6
assert sum(r['sex_qc']=='?' for r in audit)==3
counts = read('fragments')
assert sum(int(r['local']) for r in counts if r['state']=='all')==141142
for pool in LIBS:
    subset = {r['state']:r for r in counts if r['pool']==pool}
    total = subset.pop('all')
    for k in total:
        if k not in ('state','pool'):
            assert int(total[k])==sum(int(r[k]) for r in subset.values()),(pool,k)
    if '-M-' in pool:
        d = next(r for r in read('robustness') if r['pool']==pool and r['gate']=='main')
        assert d['frags_support']==subset['testis_support']['106675']
        assert int(d['frags_support'])+int(d['frags_rest'])==int(total['106675'])
        assert d['frags_support']==d['endpoints_support']
        assert d['frags_rest']==d['endpoints_rest']
print('All twelve pool totals, library labels and independent 106675 counts checked.')
