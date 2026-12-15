"""Select caput controls by structure and abundance before testing precursor evidence."""
from collections import defaultdict
import gzip,pickle,sys
import pandas as pd
import numpy as np

def union(intervals):
    out=[]
    for lo,hi in sorted(intervals):
        if out and lo<=out[-1][1]:
            out[-1]=(out[-1][0],max(hi,out[-1][1]))
        else: out.append((lo,hi))
    return out

def choose(gtf,tpm,atlas):
    genes=defaultdict(list)
    exons=defaultdict(lambda:defaultdict(list))
    meta={}
    with gzip.open(gtf,'rt') as f:
        for line in f:
            if line[0]=='#':continue
            chr_,_,kind,lo,hi,_,strand,_,a=line.rstrip().split('\t')
            if kind not in ['exon','gene']:continue
            lo,hi=int(lo)-1,int(hi)
            name=a.split('gene_name "')[1].split('"')[0]
            if kind=='gene':
                genes[chr_].append((lo,hi,name))
                meta[name]=(chr_,strand,lo,hi)
            else:
                tx=a.split('transcript_id "')[1].split('"')[0]
                exons[name][tx].append((lo,hi))
    df=pd.read_csv(tpm,sep='\t',keep_default_na=False)
    df=df.loc[~df.name.duplicated(keep=False)].set_index('name')
    cols=lambda pat:df.filter(regex=pat).mean(axis=1)
    mean=cols('_ep$')
    enriched=(mean+.1)/(pd.concat([cols('_t$'),cols('_ad$')],axis=1).max(axis=1)+.1)
    ctrl=cols('^c.*_ep$')
    carrier=cols('^d.*_ep$')
    a=pd.read_csv(atlas,sep='\t',index_col=0)
    a=a/a.sum()*1e6
    pc=a[['PC05','PC10','PC15']].max(axis=1)
    specific=(pc+1)/(a[['basal','clear_narrow','other']].max(axis=1)+1)
    rows=[]
    for name in mean[(mean>2)&(mean<90)&(enriched>=3)].index.union(['Nr0b1','Gk','Prm1','Prm2','Tnp1','Tnp2','Odf1','Smcp','Gapdhs','Cst11','Lcn5','Gpx5','Wfdc2','Spink8','Lipg','Wfdc8']):
        if name not in meta: continue
        chrom,strand,lo,hi=meta[name]
        ex=union([ij for li in exons[name].values() for ij in li])
        n=sum(b-a for a,b in ex)
        rows.append((name,len(exons[name]),n,hi-lo-n,len(ex)-1,ctrl[name],carrier[name],enriched[name],pc.get(name,0),specific.get(name,0)))
    d=pd.DataFrame(rows,columns=['name','ntx','exonic','intronic','nb','control','carrier','enrich','PC','specific']).set_index('name')
    ratios=d[['exonic','intronic','carrier']]/d.loc['Nr0b1',['exonic','intronic','carrier']]
    d['score']=np.abs(np.log2(ratios.clip(lower=.0001))).sum(axis=1)+abs(d.nb-1)*.7
    d.sort_values('score').to_csv('candidates_private.tsv',sep='\t',float_format='%.3f')
    return meta,dict(genes),{k:dict(v) for k,v in exons.items()}
if __name__=='__main__':
    with open('ann.pickle','wb') as out:pickle.dump(choose(*sys.argv[1:]),out)
