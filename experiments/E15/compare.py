"""Test external signatures in eight adult caput libraries. Run after atlas.py and public_xlsx.py."""
import sys
import numpy as np
from scipy.stats import spearmanr
import pandas as pd
from exact import test

rng=np.random.default_rng(1982)
read=lambda path:pd.read_csv(path,sep='\t',index_col=0)
project=read(sys.argv[1]).set_index('name')
project=project.loc[project.index.notna() & ~project.index.duplicated(keep=False)]
cols=sorted(k for k in project if k.endswith('_ep'))
assert len(cols)==8 and ''.join(c[0] for c in cols)=='ccccdddd'
e=project[cols].dropna()
baseline=e.mean(axis=1)
l=np.log2(1+e)
y=l.iloc[:,4:].mean(axis=1)-l.iloc[:,:4].mean(axis=1)
valid=baseline[baseline>=1].drop(['Nr0b1','Gk','Tab3','Samt3','5430427O19Rik','Gm14762'],errors='ignore').sort_values()
ref=read('reference.tsv')
log=np.log2(1+ref)
sham,bod,contra,uod,wt,ko=[log.iloc[:,i:i+3].mean(axis=1) for i in range(0,18,3)]
print('Gyk',ref.loc['Gyk'].values.reshape(6,3).mean(axis=1))
D=pd.DataFrame(dict(U=uod-contra,B=bod-sham,N=ko-wt,Bextra=(bod-sham)-(uod-contra),C=sham-contra))
D=D.loc[(ref.mean(axis=1)>=1)&ref.index.isin(valid.index)]
print('matched eligible',len(D),'genome',len(valid))
panels={}
for k in D:
    print(k,'rho',round(spearmanr(y[D.index],D[k]).statistic,3))
    gene=pd.concat([D[k].nlargest(35),D[k].nsmallest(35)])
    panels[k]=np.sign(gene)
common=D.loc[(D.U<=-1)&(D.N<=-1)&(D.B<=-1)]
extra=D.loc[(D.B<=-1)&(D.N.abs()<=.35)&(D.U.abs()<=.35)]
print('counts',len(common),len(extra))
panels['shared_loss']=pd.Series(-1.,index=common.index)
panels['bilateral_loss']=pd.Series(-1.,index=extra.index)
at=read('atlas_counts.tsv')
atlas=at/at.sum()*1e6
for block in [['Caput','Corpus','Cauda','Vasdef'],['PC05','PC10','PC15','otherPC','clear_narrow','basal','other']]:
    for k in block:
        x=atlas[k]
        ratio=(x+5)/(atlas[[t for t in block if t!=k]].max(axis=1)+5)
        top=ratio[(x>=50)&(ratio>=2)&ratio.index.isin(valid.index)].nlargest(25)
        if len(top)>4:panels[k]=pd.Series(1.,index=top.index)
results=[]
for k,s in panels.items():
    if len(s)==0:continue
    signed=l.loc[s.index].mul(s,axis=0).values
    obs,p,low,high=test(signed)
    eligible=valid.drop(s.index)
    yy=y.loc[eligible.index].to_numpy()
    nearest=eligible.searchsorted(valid.loc[s.index].to_numpy())
    ix=(nearest-50).clip(0,len(eligible)-100)
    null=(yy[ix+rng.integers(0,100,(5000,len(ix)))]*s.values).mean(axis=1)
    tail=(1+np.sum(abs(null-np.median(null))>=abs(obs-np.median(null))))/5001
    results.append([k,len(s),obs,p,low,high,tail,np.mean(signed[:,4:].mean(axis=1)>signed[:,:4].mean(axis=1))])
a=pd.DataFrame(results,columns=['panel','n','delta','mouse_P','LOO_low','LOO_high','gene_tail','positive_fraction'])
print(a.round(3).to_string(index=False))
a.to_csv(sys.argv[2],sep='\t',index=False,float_format='%.6g')
print('atlas',at.reindex(['Gk','Gyk','Nr0b1']).to_string())
for k in ['Gk','Nr0b1','Ovch2','Adam28','Lcn8','Lcn9','Gpx5','Crisp1','Etv4','Prm1','Tnp1','Ros1']:
    if k in e.index:print(k,np.round([e.loc[k][:4].mean(),e.loc[k][4:].mean(),y[k]],3))
# Coherent multi-marker alternatives and an independent public positive control.
tmp=l.copy()
g=np.array([0.]*4+[1.]*4)
print("shared median response reference U/N/B",common[['U','N','B']].median().round(2).to_dict())
print("shared median response project",round(y[common.index].median(),3))
testis=project[sorted(k for k in project if k.endswith('_t'))].dropna()
pc=['PC05','PC10','PC15','Caput','Corpus','basal','clear_narrow','shared_loss','bilateral_loss']
covariates={k:tmp.loc[s.index].mean().values for k,s in panels.items() if k in pc}
for k,genes in [('postmeiotic','Prm1 Prm2 Tnp1 Tnp2 Acrv1 Smcp Odf1 Pgk2'),('flagella','Akap4 Odf2 Gapdhs Ldhc Catsper1 Dnah17 Tekt2')]:
    covariates[k]=l.loc[l.index.intersection(genes.split())].mean().values
covariates['testis-selective']=l.loc[testis.index[(testis.mean(axis=1)>100)&(testis.index.isin(l.index))&(testis.mean(axis=1)>baseline.reindex(testis.index)*100)].difference(['Gk','Nr0b1'])].mean().values
adj=[]
for k,c in covariates.items():
    X=np.column_stack([np.ones(8),g,c])
    assert np.linalg.matrix_rank(X)==3
    item=[k,np.corrcoef(c,g)[0,1]]
    for gene in ('Nr0b1','Gk'):
        item.append(np.linalg.lstsq(X,tmp.loc[gene].values,rcond=None)[0][1])
    adj.append(item)
adj=pd.DataFrame(adj,columns=['covariate','cor_genotype','Nr0b1','Gk'])
adj.to_csv(sys.argv[3],sep='\t',index=False,float_format='%.5g')
print(adj.round(3).to_string(index=False))

uv=D[D.U<=-1]
print('defined only by U',len(uv),'N and B reference medians',uv[['N','B']].median().round(3).values,'project',round(y[uv.index].median(),3))
