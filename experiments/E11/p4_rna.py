"""Conditional label join, P4 and broad steroid-related programs.
Usage: python p4_rna.py private_pdf_directory private_gene_tpm.tsv
The matrix has a gene column, columns like <mouse>_ad or _t or _ep, then name.
"""
import csv
import math
import sys
from itertools import permutations, product, combinations
from statistics import mean, median
from audit import assays, holm

# Exploratory focused panels. Sterol and input scores are relative RNA states,
# not reaction rates. A single gene can have multiple functional roles.
models = {
    'ad': {'sterol':'Hmgcs1 Hmgcr Mvk Mvd Fdps Fdft1 Sqle Lss Dhcr7 Sc5d',
           'entry':'Star Cyp11a1 Hsd3b1',
           'downstream':'Cyp21a1 Cyp11b1'},
    't':  {'entry':'Star Cyp11a1 Hsd3b1',
           'downstream':'Cyp17a1 Hsd17b3'}
}

def matrix(filename):
    with open(filename) as f:
        reader=csv.DictReader(f,delimiter='\t')
        cols=reader.fieldnames[1:-1]
        required={g for model in models.values() for gs in model.values() for g in gs.split()}
        table={}
        for row in reader:
            g=row['name']
            if g in required:
                assert g not in table
                table[g]={col:float(row[col]) for col in cols}
        assert set(table)==required
    return cols,table

def check(serum,cols):
    keys={r['key'] for r in serum}
    by_tissue={t:{col[:-len(t)-1] for col in cols if col.endswith('_'+t)} for t in ('ad','ep','t')}
    assert len(cols)==len(set(cols))==23
    assert keys==by_tissue['t']==by_tissue['ep']
    assert len(by_tissue['ad'])==7 and by_tissue['ad']<keys
    assert next(iter(keys-by_tissue['ad'])).startswith('c')
    return by_tissue

def concordance(score,p4,groups):
    pairs=[(i,j) for g in groups for i,j in combinations(g,2)]
    def signed(y):
        vals = [(score[i]-score[j])*(y[i]-y[j]) for i,j in pairs]
        return sum((x>0)-(x<0) for x in vals)
    s=signed(p4)
    null=[signed({old:p4[new] for g,perm in zip(groups,assignment) for old,new in zip(g,perm)})
          for assignment in product(*[permutations(g) for g in groups])]
    return s,len(pairs),sum(abs(x)>=abs(s) for x in null)/len(null),len(null)

def run(serum,cols,tpm):
    matches=check(serum,cols)
    p4={r['key']:r['P4'] for r in serum}
    days={r['key']:r['date'] for r in serum}
    pvalues=[]
    print('tissue score n(C,D) median-log2TPM-difference within C / D signed pairs | combined signed/total P permutations | date+group signed/total P permutations')
    for label in ['ad','t','ad_excluding_degraded']:
        t=label.split('_')[0]
        ms=models[t]
        ids=sorted(matches[t]-({'c5'} if label=='ad_excluding_degraded' else set()))
        groups=[[k for k in ids if k[0]==g] for g in 'cd']
        blocks=[[k for k in g if days[k]==day] for g in groups for day in sorted(set(days.values()))]
        for name,gs in ms.items():
            score={k:mean(math.log2(1+tpm[g][k+'_'+t]) for g in gs.split()) for k in ids}
            wt,inv=[median(score[k] for k in g) for g in groups]
            within=[concordance(score,p4,[g])[0] for g in groups]
            (s,n,p,nperm),(sd,nd,pd,npermd)=[concordance(score,p4,z) for z in (groups,blocks)]
            if label==t: pvalues.append(p)
            print(label,name,list(map(len,groups)),round(inv-wt,3),within,
                  f'{s}/{n}',round(p,4),nperm,f'{sd}/{nd}',round(pd,4),npermd)
    print('Holm within-group p across five', [round(x,4) for x in holm(pvalues)])
if __name__=='__main__':
    run(assays(sys.argv[1]),*matrix(sys.argv[2]))
