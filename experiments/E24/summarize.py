"""Return only group summaries and model-based detection probabilities."""
from pathlib import Path
import math,sys
from statistics import median
from collections import Counter
import pandas as pd
from seeds24 import PANEL,MATCHED,HIGH,SPERM
from power import power

def load(folder):
    recs=[]
    for file in sorted(folder.glob('[cd]*_*.tsv')):
        mouse,t=file.stem.split('_')
        d=pd.read_csv(file,sep='\t')
        assert t in ('ep','t') and mouse[0] in 'cd' and set(d.gene)==set(PANEL)
        assert len(d)==2*len(PANEL) and (d.M+d.P==d['any']).all()
        recs.append(d.assign(mouse=mouse,tissue=t,group=mouse[0]))
    x=pd.concat(recs,ignore_index=True)
    assert x.groupby(['tissue','group']).mouse.nunique().eq(4).all() and x.mouse.nunique()==8
    return x

def save(df,folder,name):
    pd.DataFrame(df).to_csv(folder/name,sep='\t',index=False,float_format='%.6g')

def summaries(x,folder):
    totals=x.groupby(['tissue','group','gene','strand'],as_index=False).sum(numeric_only=True)
    blocks=x.groupby(['tissue','group','gene','strand'])
    for col in ['P','Q','J','L','R','I','EI']:
        totals['n_'+col]=blocks[col].apply(lambda a:int((a>0).sum())).to_numpy()
    totals['per_million']=1e6*totals['any']/totals.pairs
    save(totals,folder,'support.tsv')
    g=x[x.strand.eq('sense')]
    target=g[g.gene.eq('Nr0b1') & g.tissue.eq('ep') & g.group.eq('d')]
    n=int(target['any'].sum())
    assert n>0
    rows=[]
    for ref,part in [('testis_target',g[g.gene.eq('Nr0b1')&g.tissue.eq('t')]),
                     ('caput_nearest',g[g.gene.eq(MATCHED[0])&g.tissue.eq('ep')&g.group.eq('d')]),
                     ('caput_markers',g[g.gene.isin(MATCHED)&g.tissue.eq('ep')&g.group.eq('d')]),
                     ('caput_high',g[g.gene.isin(HIGH)&g.tissue.eq('ep')&g.group.eq('d')]),
                     ('caput_sperm',g[g.gene.isin(SPERM)&g.tissue.eq('ep')&g.group.eq('d')]),
                     ('testis_sperm',g[g.gene.isin(SPERM)&g.tissue.eq('t')&g.group.eq('d')])]:
        for endpoint in ['P','Q','uniq_boundary','J']:
            k,N=int(part[endpoint].sum()),int(part['any'].sum())
            assert 0<=k<=N and N>0
            po=power(n,k,N)
            genes=part.groupby('gene')[[endpoint,'any']].sum()
            ps=[power(n,int(z[endpoint]),int(z['any'])) for _,z in genes.iterrows() if z['any']>0]
            rows.append(dict(reference=ref,endpoint=endpoint,ref_count=k,ref_depth=N,
                             target_observed=int(target[endpoint].sum()),target_depth=n,
                             expected=n*(k+.5)/(N+1),prob_detect=po,
                             prob_single_gene_min=min(ps),prob_single_gene_median=median(ps),
                             prob_single_gene_max=max(ps)))
    save(rows,folder,'detection.tsv')
    print('depth',n,'P',target.P.sum(),'Q',target.Q.sum(),'J',target.J.sum(),
          'boundary',target.uniq_boundary.sum(),'5pct_zero_limit',1-.05**(1/n))
    print(totals.loc[totals.gene.eq('Nr0b1'),['tissue','group','strand','pairs','any','J','P','Q','L','R','I','A','B','F','EI','uniq_pre','uniq_boundary','n_P','n_Q']].to_string(index=False))

if __name__=='__main__':
    folder=Path(sys.argv[1])
    summaries(load(folder),folder)
