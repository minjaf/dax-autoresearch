"""Map GSE277646 OCRs through the short model and the alternative long intervals. Run in GEO suppl directory."""
from pathlib import Path
import pandas as pd

def project(p):
    # Dax-short mm10, half open
    b,c,d,e,f=85784511,85785433,85789140,85790463,86073760
    if p<b: return "A", p
    if p<c: return "lossB",None
    if p<d: return "invC", b+(d-1-p)
    if p<e: return "lossD",None
    if p<f: return "invE", b+(d-c)+(f-1-p)
    return "F", p-((c-b)+(e-d))

def design(a,z,w,left=85715333,right=86075537):
    if left+w<=a<z<=right-w: return "lost"
    if z<=left-w or a>=right+w:return "retained"
    return "boundary"

def run():
    here=Path('.')
    df=pd.read_csv(next(here.glob("GSE277646*count.csv.gz")),sep="\t")
    g={}
    for c in df.columns[6:]:
        g.setdefault('_'.join(c.split('_')[:2]), []).append(c)
    assert len(g)==8 and all(len(v)==3 for v in g.values())
    total=df.iloc[:,6:].sum()
    locus=df[(df.Chr.str.removeprefix('chr')=='X')&(df.End>85701936)&(df.Start<=86195947)]
    calls={}
    for k in sorted(g):
        bed=pd.read_csv(next(here.glob("GSE277646_"+k+"_*.bed.gz")),sep="\t",header=None,dtype={0:str})
        calls[k]=bed[bed[0].str.removeprefix("chr")=="X"]
    records=[]
    for _,r in locus.iterrows():
        a,z=int(r.Start)-1,int(r.End)
        assert z-a==r.Length
        mid=(a+z-1)//2
        seg,alt=project(mid)
        assert project(a)[0]==project(z-1)[0]
        row=dict(id=r.Geneid,start0=a,end=z,short=seg,mid0=mid,alt_mid0=alt)
        for name,pos in [('Gk',85776818),('Nr0b1',86191763),('Tasl',85870353)]:
            row[name+'_wt']=abs(pos-mid)
            row[name+'_short']=abs(project(pos)[1]-alt) if alt is not None else None
        row['long_founder']=design(a,z,2,85715059,86073758)
        for margin in (0,5000,15000):row[f'long_{margin}']=design(a,z,margin)
        positive=[]
        for k,b in calls.items():
            if ((b[1]<z)&(b[2]>a)).any():positive.append(k)
            v=r[g[k]].astype(float)/total[g[k]]*1e6
            row[k]=round(float(v.median()),2)
        row['consensus']=','.join(positive) or 'none'
        records.append(row)
    result=pd.DataFrame(records)
    result.to_csv('atac.tsv',sep='\t',index=False)
    print(result.to_csv(sep='\t',index=False))
if __name__=='__main__':run()
