"""Summarize public sample-level comparisons without pooling cells between samples."""
import csv,statistics,collections

def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f,delimiter='\t'))
def med(values):return round(statistics.median(values),3)
def run():
    samples=rows('samples.tsv')
    print('Input, retained',sum(int(r['input']) for r in samples),sum(int(r['qc']) for r in samples))
    for tissue in ('gonad','adrenal'):
        print(tissue, sum(int(r['qc']) for r in samples if r['tissue']==tissue))
    a=rows('detection.tsv')
    a=[r for r in a if int(r['n1000'])>=25]
    control={ (r['gsm'],r['gene'],r['pop']):float(r['pct1000']) for r in a}
    bins=collections.defaultdict(list)
    for r in a:
        bins[(r['pop'],r['gene'])].append(r)
    print("Matched comparisons, jointly eligible libraries with higher standardized detection")
    for x,y in [('fetal_like','definitive_like'),('fetal_clean','definitive_clean'),('support','testis_steroid')]:
        for gene in ('NR0B1','GK','TASL','SOX9'):
            d=[v-control[(gsm,gene,y)] for (gsm,g,p),v in control.items()
               if g==gene and p==x and (gsm,gene,y) in control]
            print(x,y,gene,sum(diff>0 for diff in d),len(d))
    output=[]
    for (p,g),v in sorted(bins.items()):
        def above(control_group):
            scores=[(float(r['pct1000']),control.get((r['gsm'],g,control_group))) for r in v]
            return '%d/%d'%(sum(x>y for x,y in scores if y is not None),sum(y is not None for x,y in scores))
        out=dict(pop=p,gene=g,libraries=len(v),cells=sum(int(r['cells']) for r in v),positive=sum(int(r['positive']) for r in v),
                 median_pct=med([float(r['pct']) for r in v]),median_pct1000=med([float(r['pct1000']) for r in v]),
                 median_UMIppm=med([float(r['UMIppm']) for r in v]),
                 above_vascular=above('vascular'),above_stroma=above('stroma'),above_immune=above('immune'))
        output.append(out)
    with open('summary.tsv','w',newline='') as f:
        w=csv.DictWriter(f,output[0].keys(),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(output)
if __name__=='__main__':run()
