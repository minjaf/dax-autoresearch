"""Reconcile the public source counts with independent alignment summaries."""
import csv


def table(path):
    with open(path) as f:
        return list(csv.DictReader(f,delimiter='\t'))


expression={(r['matrix'],r['state'],r['gene']):r for r in table('expression.tsv')}
alignment={(r['gene'],r['stage'],r['group']):r for r in table('mapping.tsv')}
for row in table('expression.tsv'):
    if row['matrix']=='raw_matrix' and row['state'] in ('called','retained'):
        key='all' if row['state']=='called' else 'retained'
        target=expression['filter_matrix',key,row['gene']]
        for k in ('del_umis','wt_umis','del_detected','wt_detected','del_cells','wt_cells'):
            assert row[k]==target[k]
for gene in ['Gk','Nr0b1','Tab3','5430427O19Rik','Sox9']:
    for group in ['del','wt']:
        called=expression['filter_matrix','all',gene]
        mapped=alignment[gene,'called',group]
        if gene=='5430427O19Rik' and group=='del':
            assert called['del_umis']=='' and mapped['strict']=='0'
        else:
            assert mapped['strict']==called[group+'_umis']
            assert mapped['positive']==called[group+'_detected']
        for k in ['strict','positive','spliced','assigned']:
            assert int(alignment[gene,'translated',group][k]) == (
                int(mapped[k])+int(alignment[gene,'uncalled',group][k]))
print('All aggregate checks passed')
