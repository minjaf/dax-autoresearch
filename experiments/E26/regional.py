"""Fit reference mixtures, holding out the locus. Use counts rather than TPM for compatibility."""
import sys
from pathlib import Path
import gzip
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from mixture import mixture

ref=pd.read_csv(next(Path().glob('GSE181426*.gz')),sep='\t',index_col=0)
assert ref.index.is_unique
ref=ref[ref.index.str.startswith("ENSMUSG")].astype(float)
project=pd.read_csv(sys.argv[1],sep='\t',index_col=0)
names=project.pop('name')
project.index=project.index.str.split('.').str[0]
assert project.index.is_unique
names.index=project.index
target=['ENSMUSG00000025056','ENSMUSG00000025059']
assert list(names.loc[target])==['Nr0b1','Gk']
ids=ref.index.intersection(project.index)
def cpm(x):
    z=x.loc[ids]
    return z/z.sum()*1e6
ref=cpm(ref)
project=cpm(project)
tissues=['Ca','Cd','Co','Dd','Ed','Is','Te']
def matrix(age):
    grouped=[ref[[f'{age}M-{t}{i}' for i in range(1,5)]] for t in tissues]
    return pd.DataFrame({t:x.mean(axis=1) for t,x in zip(tissues,grouped)})
locus=set(target)
with gzip.open(sys.argv[2],'rt') as gtf:
    for row in gtf:
        if not row.startswith('chrX\t'):continue
        c=row.split('\t')
        if c[2]=='gene' and int(c[3])<86450000 and int(c[4])>85400000:
            locus.add(c[8].split('gene_id "')[1].split('.')[0])
assert len(locus)>10
m=matrix(3)
print('shared',len(ids),'locus excluded',len(locus))
print('3m reference CPM',m.loc[target].round(3).to_string())
print('21m reference CPM',matrix(21).loc[target].round(3).to_string())

def panel(frame):
    parts=[[],[]]
    for t in tissues:
        other=frame.drop(columns=t).max(axis=1)
        score=(frame[t]+2)/(other+2)
        # Independent of project expression. Distinct, disjoint fit and evaluation sets.
        v=score[(frame[t]>=30)&(score>1.4)&(~score.index.isin(locus))].nlargest(60)
        print(t,len(v),end=' ')
        for j in (0,1):parts[j].extend(list(v.index[j::2]))
    print()
    return parts

groups=lambda tag:sorted(c for c in project if c.endswith('_'+tag))
obs=[]
def run(age):
    m=matrix(age)
    panels=panel(m)
    snr=0.
    for i in range(2):
        fit,hold=panels[i],panels[1-i]
        mat=m.loc[fit].values
        val=m.loc[hold].values
        assert not set(fit)&(set(hold)|locus)
        project_mix={}
        for tag in ('ep','t'):
            cs=groups(tag)
            preds=[]
            for c in cs:
                w=mixture(mat,project.loc[fit,c].values)
                preds.append(w)
            W=np.array(preds)
            project_mix[tag]=W
            err=np.array([spearmanr(x,y).statistic for x,y in zip(W@val.T,project.loc[hold,cs].values.T)])
            means=W.reshape(2,4,7).mean(axis=1)
            predicted=means@m.loc[target].values.T
            observed=project.loc[target,cs].values.reshape(2,2,4).mean(axis=2).T
            print(age,i,tag,'heldout rho',np.round([err.min(),np.median(err)],2))
            for k in range(2):
                obs.append([age,i,tag,'carrier' if k else 'control',np.median(err[k*4:k*4+4]),*means[k],*observed[k],*predicted[k]])

            actual=project.loc[hold,cs].values
            fitted=val@W.T
            delta=lambda a:np.log2(1+a[:,4:].mean(1))-np.log2(1+a[:,:4].mean(1))
            print('effect rho',round(spearmanr(delta(actual),delta(fitted)).statistic,3),
                'median absolute error vs zero',np.round([np.median(abs(delta(fitted)-delta(actual))),np.median(abs(delta(actual)))],3))
        # Deliberate shifts among the three most relevant neighboring regions, and a testis spike.
        # Opposite age provides a stress test of signature shift, not a project calibration.
        if i==0:
            opposite=matrix(21 if age==3 else 3).loc[fit].values
            for label,A in [('same',mat),('other_age',opposite)]:
                for t in ['Ed','Is','Te']:
                    mix=np.zeros(7)
                    mix[0]=.85
                    mix[tissues.index(t)]=.15
                    print(label,t,'assigned',round(mixture(mat,A@mix)[tissues.index(t)],3))
for age in [3,21]:run(age)
ans=pd.DataFrame(obs,columns=['age','split','tissue','group','heldout_rho',*tissues,'Nr_obs','Gk_obs','Nr_pred','Gk_pred'])
ans.to_csv(sys.argv[3],sep='\t',index=False,float_format='%.5g')
print(ans.groupby(['tissue','group']).mean().round(3).to_string())
for tag in ['ep','t']:
    raw=project[groups(tag)].loc[target].values
    c,d=raw[:,:4].mean(1),raw[:,4:].mean(1)
    loss=c>d
    print(tag,'minimum RNA replacement at zero incoming expression',1-d[loss]/c[loss])
    if tag=='ep':
        print('Nr0b1 CPM required in a 0.5/2/10% source',np.round(c[0]+(d[0]-c[0])/np.array([.005,.02,.1]),2))

# Exploratory extremeness among other genes of similar pooled abundance.
for tag in ['ep','t']:
    cs=groups(tag)
    summ=project[cs]
    mu=summ.mean(axis=1)
    data=summ.to_numpy()
    def shifts(z):
        return np.log2(1+z[:,4:].mean(1))-np.log2(1+z[:,:4].mean(1))
    contrast=pd.Series(shifts(data),index=summ.index)
    for g in target:
        ctrl=(mu.drop(list(locus),errors='ignore')-mu[g]).abs().nsmallest(500).index
        print(tag,g,'contrast',round(contrast[g],4),'matched larger or tied',sum(abs(contrast[ctrl])>=abs(contrast[g])), 'out of 500')
    for g in 'Pax8 Krt8 Krt18 Krt19 Wnt9b Cdh1 Sox9 Amh Dmrt1 Wt1 Slc9a3 Esr1 Foxj1 Ccdc153 Cfap54'.split():
        ii=names.index[names.eq(g)].intersection(summ.index)
        if len(ii)==1:
            u=summ.loc[ii[0]].values
            print(tag,g,'CPM',round(u[:4].mean(),3),round(u[4:].mean(),3))

