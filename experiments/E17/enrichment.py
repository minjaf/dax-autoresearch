"""Fixed-interval support-state enrichment. Counts are descriptive per pool."""
import csv


def calculate(rows):
    for pool in sorted({r['pool'] for r in rows}):
        sex = pool.split('-')[1]
        label = 'testis_support' if sex == 'M' else 'ovary_support'
        subset = {r['state']:r for r in rows if r['pool']==pool}
        if label not in subset:
            continue
        s, t = subset[label], subset['all']
        if s['local'] == 'NA':
            continue
        for i in (k for k in t if k.isdigit()):
            in_s = int(s[i])
            out = int(t[i]) - in_s
            row = dict(pool=pool, state=label, interval=i,
                       support_fragments=in_s, rest_fragments=out)
            for denom in ['local','peak_counts']:
                n, m = int(s[denom]), int(t[denom])-int(s[denom])
                row['ratio_'+denom] = round(in_s*m/(n*out),3) if n and m and out else 'NA'
            yield row


if __name__ == '__main__':
    with open('fragments.tsv') as src:
        rows = list(calculate(list(csv.DictReader(src,delimiter='\t'))))
    with open('enrichment.tsv','w') as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys(), delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
