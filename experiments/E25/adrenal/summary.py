"""Paired population comparisons across libraries without treating cells as replicates."""
from pathlib import Path
import csv, statistics

def report():
    with open("detection.tsv") as f: d=list(csv.DictReader(f,delimiter='\t'))
    data={(r['filter'],r['gene'],r['gsm'],r['pop']):float(r['pct1000'])
          for r in d if int(r['n1000'])>=25}
    samples={r['gsm']:int(r['wpf']) for r in d}
    metrics=[('cortex',['vascular','stroma']),('cortex_clean',['vascular','stroma']),
             ('fetal_like',['definitive_like']),('fetal_clean',['definitive_clean']),
             ('cortex',['immune']),('cortex_clean',['immune'])]
    out=[]
    for rule in ['E19','deep']:
        for g in ('NR0B1','GK','TASL','SOX9','NR5A1','MC2R','CYP11B1','ACOT9'):
            for pop,controls in metrics:
                diff={gsm:data[rule,g,gsm,pop]-max(data[rule,g,gsm,c] for c in controls)
                    for gsm in samples if all((rule,g,gsm,p) in data for p in [pop]+controls)}
                n=len(diff);k=sum(y>0 for y in diff.values())
                rest=[y for gsm,y in diff.items() if samples[gsm]!=5]
                kr=sum(y>0 for y in rest)
                status='undercovered' if n<3 else ('supported' if k/n>=.8 and rest and kr/len(rest)>=.8 else 'inconsistent')
                out.append(dict(filter=rule,gene=g,pop=pop,comparators='+'.join(controls),
                    positive=k,eligible=n,positive_no5=kr,eligible_no5=len(rest),
                    median_delta_pp=round(statistics.median(diff.values()),5) if n else 'NA',
                    status=status))
    with open('contrasts.tsv','w',newline='') as f:
        w=csv.DictWriter(f,out[0].keys(),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(out)
if __name__=='__main__':report()
