"""Re-score deposited E-MTAB-5704 RMA intensities and compare direction to mouse adrenal.
Requires contrasts.tsv from panels.py, uses Atlas only for gene ↔ probe identifiers.
"""
from itertools import combinations
from pathlib import Path
import hashlib
from urllib.request import urlopen
from zipfile import ZipFile
import pandas as pd
import numpy as np
from panels import common,extra,ratios,read,contrast
import sys

FILES = {
 'ext_3':('https://ftp.ebi.ac.uk/pub/databases/microarray/data/experiment/MTAB/E-MTAB-5704/E-MTAB-5704.processed.1.zip',
          'ca3807282a7a930465f1f6fadbaf8dd5ffec38ccd96ad6c7753852f332053e53'),
 'ext_8':('https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/experiments/E-MTAB-5704/E-MTAB-5704_A-AFFY-45-analytics.tsv',
          '5492954f9132e0ebc57d2dd17ad652940a81068ccdfc0b2f8bf136573dbfb403')
}

def get_file(label):
    url,digest=FILES[label]
    p=Path(label)
    if not p.is_file():
        with urlopen(url,timeout=120) as stream: p.write_bytes(stream.read())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
    return p

def read_acth():
    with ZipFile(get_file('ext_3')) as z, z.open('myresults_ae.txt') as f:
        raw=pd.read_csv(f,sep='\t',skiprows=[1],index_col=0)
    ann=pd.read_csv(get_file('ext_8'),sep='\t',usecols=['Gene Name','Design Element'])
    ann=ann.dropna().drop_duplicates()
    ann=ann[~ann['Design Element'].duplicated(keep=False)].set_index('Design Element')
    data=raw.join(ann,how='inner').groupby('Gene Name').mean()
    assert len(data)>10000
    ctrl=data.columns.str.endswith('_Control')
    acth=data.columns.str.endswith('_ACTH')
    assert ctrl.sum()==5 and acth.sum()==6
    return data.loc[:,ctrl|acth],ctrl

def test(score,ctrl):
    delta=score[~ctrl].mean()-score[ctrl].mean()
    ctrl_sets=np.array(list(combinations(range(len(score)),5)))
    controls=score.to_numpy()[ctrl_sets].sum(axis=1)
    null=(score.sum()-controls)/6-controls/5
    return delta,np.mean(abs(null)>=abs(delta)-1e-10)

def main():
    data,ctrl=read_acth()
    tab=pd.read_csv('contrasts.tsv',sep='\t')
    tab=tab.loc[tab.scale=='logTPM'].pivot(index='panel',columns='tissue',values='delta')
    scores={}; coverage={}; mouse={}
    tpm=read(Path(sys.argv[1]),'tpm')
    ad=np.log2(1+tpm.loc[:,tpm.columns.str.endswith('_ad')])
    print('Maximum adrenal Akr1c18 logTPM:',ad.loc['Akr1c18'].max())
    for label,genes in {**common,**extra['ad']}.items():
        wanted=[g for g in genes.split() if g!='Aldoa']
        valid=[g for g in wanted if g in data.index]
        if not valid: continue
        coverage[label]=str(len(valid))+'/'+str(len(wanted))
        scores[label]=data.loc[valid].mean()
        mouse[label]=ad.loc[valid].mean()
    for l,r in ratios['ad']:
        if l in scores and r in scores:
            label=l+'-minus-'+r
            scores[label]=scores[l]-scores[r]
            mouse[label]=mouse[l]-mouse[r]
            coverage[label]=coverage[l]+' vs '+coverage[r]
    rows=[]
    for label,score in scores.items():
        rows.append([label,coverage[label],*test(score,ctrl),contrast(mouse[label])[0],*tab.loc[label,['ad','ad_no_degraded','ad_second_day']]])
    pd.DataFrame(rows,columns=['panel','ACTH_coverage','ACTH_RMA_delta','ACTH_exact_p','mouse_same_genes','mouse_logTPM','mouse_no_degraded','mouse_day2']).to_csv('acth.tsv',sep='\t',float_format='%.5g',index=False)

if __name__=='__main__': main()
