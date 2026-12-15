"""R5 E20 exploratory panels. Ratios and small exact contrasts, no fitted cell proportions."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
from contrast import exact_contrast

common = {
    'sterol': 'Hmgcs1 Hmgcr Mvk Pmvk Mvd Idi1 Fdps Fdft1 Sqle Lss Cyp51 Msmo1 Hsd17b7 Sc5d Dhcr7 Dhcr24',
    'early_sterol': 'Hmgcs1 Hmgcr Mvk Pmvk Mvd Idi1 Fdps',
    'late_sterol': 'Fdft1 Sqle Lss Cyp51 Msmo1 Hsd17b7 Sc5d Dhcr7 Dhcr24',
    'uptake': 'Scarb1 Ldlr',
    'entry': 'Star Cyp11a1 Hsd3b1',
    'glycerol_network': 'Aqp7 Aqp9 Gpd1 Gpd2 Gpat3 Lpin1',
    'glycolysis': 'Hk1 Gpi1 Pfkl Aldoa Tpi1 Gapdh Pgk1 Pgam1 Eno1 Pkm',
    'TCA': 'Cs Aco2 Idh3a Ogdh Dlst Suclg1 Sdha Fh1 Mdh2',
    'fatty_acid_oxidation': 'Cpt1a Cpt2 Acadvl Acadm Acads Hadha Hadhb Echs1',
    'lipogenesis': 'Acly Acaca Fasn Scd1 Elovl6',
    'blood': 'Alas2 Hba-a1 Hba-a2 Hbb-bs Hbb-bt',
    'immediate': 'Fos Jun Egr1 Atf3 Dusp1',
    'cycling': 'Mki67 Ccna2 Ccnb2 Tk1',
    'Gk': 'Gk', 'Nr0b1': 'Nr0b1', 'Star':'Star','Cyp11a1':'Cyp11a1','Hsd3b1':'Hsd3b1'
}
extra = {
 'ad': {
    'conversion':'Cyp21a1 Cyp11b1',
    'cortex':'Nr5a1 Mc2r Mrap Akr1b7',
    'zona_glomerulosa':'Wnt4 Ecrg4 Cyp11b2',
    'medulla':'Th Dbh Pnmt Chga Chgb',
    'capsule':'Rspo3 Gli1 Shh',
    'maintenance':'Wnt4 Axin2 Lef1 Shh Gli1 Rspo3',
    'adipose':'Adipoq Ucp1 Retn',
    'ACTH_reception':'Mc2r Mrap',
    'Akr1c18':'Akr1c18',
    'Srd5a':'Srd5a1 Srd5a2',
    'ACTH_up_extra':'Npc1 Osbpl6 Akr1c18 Mki67 Ccna2 Ccnb2 Tk1',
    'ACTH_down_extra':'Acat1 Acat2 Cyp27a1 Cyp7b1 Hsd3b7 Insig1 Srd5a1 Srd5a2',
    'disposal':'Cyp27a1 Cyp7b1 Hsd3b7',
    'traffic':'Npc1 Osbpl6',
    'Cyp11b1':'Cyp11b1','Cyp21a1':'Cyp21a1',
 },
 't': {
    'androgen':'Cyp17a1 Hsd17b3',
    'Leydig':'Insl3 Lhcgr',
    'Sertoli':'Sox9 Amh Dhh Fshr Wt1 Cldn11',
    'testis_Klk':'Klk1b27 Klk1b24 Klk1b21 Klk1b16',
    'Sult1e1':'Sult1e1',
 },
 'ep': {}
}
ratios = {
 'ad':[('sterol','cortex'),('sterol','entry'),('sterol','conversion'),('cortex','medulla'),
       ('entry','cortex'),('conversion','cortex'),('maintenance','cortex'),('ACTH_up_extra','ACTH_down_extra')],
 't':[('entry','Leydig'),('androgen','Leydig'),('Hsd3b1','Leydig'),('Sult1e1','Leydig')],
 'ep':[]
}
def read(root,kind):
    d=pd.read_csv(root/f'gene_{kind}.tsv',sep='\t',keep_default_na=False).drop(columns='gene')
    return d.loc[~d.name.duplicated(keep=False)].set_index('name')

def score(x,t):
    sets={**common,**extra[t]}
    s={}
    for label,genes in sets.items():
        gene_ids=genes.split()
        missing=set(gene_ids)-set(x.index)
        if missing:
            print(label,'non-unique or absent identifiers omitted',sorted(missing))
            if label=='sterol': raise ValueError('Resolve target identifiers before calibration.')
            gene_ids=[g for g in gene_ids if g in x.index]
            assert gene_ids
        s[label]=x.loc[gene_ids].mean()
    for f,g in ratios[t]:
        s[f+'-minus-'+g]=s[f]-s[g]
    return pd.DataFrame(s)

def contrast(s):
    wt=s.index.str.startswith('c')
    a,b=s[wt],s[~wt]
    return exact_contrast(a.tolist(),b.tolist())

def matched(tpm,cols,t,eligible,repeats=5000):
    # Controls match mean log expression without using genotype labels.
    x=np.log2(1+tpm[cols])
    target=common['sterol'].split()
    pool=x.loc[x.index.isin(eligible) & ~x.index.isin(target)]
    center=pool.mean(axis=1)
    candidates=np.stack([np.argsort(abs(center.to_numpy()-x.loc[g].mean()))[:100] for g in target])
    rng=np.random.default_rng(1729)
    wt=x.columns.str.startswith('c')
    delta=pool.loc[:,~wt].mean(axis=1)-pool.loc[:,wt].mean(axis=1)
    selected=np.empty((repeats,len(target)),int)
    for i,inds in enumerate(candidates):
        idx=rng.choice(inds,size=repeats)
        # Avoid duplicated genes within a panel.
        collision=(selected[:,:i]==idx[:,None]).any(axis=1)
        while collision.any():
            idx[collision]=rng.choice(inds,size=sum(collision))
            collision=(selected[:,:i]==idx[:,None]).any(axis=1)
        selected[:,i]=idx
    null=delta.to_numpy()[selected].mean(axis=1)
    signed=(x.loc[target,~wt].mean(axis=1)-x.loc[target,wt].mean(axis=1))
    return [sum(signed>0),signed.mean(),signed.median(),np.quantile(null,.025),np.quantile(null,.975),
            sum(null>=signed.mean()),repeats]

def main(folder,features):
    root=Path(folder)
    tpm,counts=[read(root,k) for k in ['tpm','counts']]
    assert tpm.shape[1]==23 and tpm.columns.equals(counts.columns) and tpm.index.equals(counts.index)
    f=pd.read_csv(features,sep='\t',header=None,keep_default_na=False)
    eligible=set(f.loc[f[3]=='protein_coding',2])
    all_scores={}; m={}
    for t in ('ad','ep','t'):
        cols=[s for s in tpm.columns if s.endswith('_'+t)]
        c=counts[cols]
        z=np.log2(c[(c>0).all(axis=1)])
        size=np.exp2(z.sub(z.mean(axis=1),axis=0).median(axis=0))
        for name,values in [('logTPM',np.log2(tpm[cols]+1)),
                            ('logCount',np.log2(c.div(size,axis=1)+1))]:
            s=score(values,t)
            s.index=s.index.str.split('_').str[0]
            all_scores[t,name]=s
        m[t]=matched(tpm,cols,t,eligible)
    ad_ids=list(all_scores['ad','logTPM'].index)
    assert len(ad_ids)==7 and 'c5' in ad_ids
    rows=[]
    for name in ['logTPM','logCount']:
        for t in ['ad','ep','t']:
            x=all_scores[t,name]
            rows.extend([[t,lab,name,*contrast(x[lab])] for lab in x])
        for spec,ids in [('ad_no_degraded',[s for s in ad_ids if s!='c5']),
                         ('ad_second_day',['c8','c9','d10','d11'])]:
            x=all_scores['ad',name].loc[ids]
            rows.extend([[spec,lab,name,*contrast(x[lab])] for lab in x])
            if name=='logTPM':
                m[spec]=matched(tpm,[s+'_ad' for s in ids],'ad',eligible)
        for other in ('t','ep'):
            for drop in [False,True]:
                ids=[s for s in ad_ids if s!='c5' or not drop]
                diff=all_scores['ad',name].loc[ids]-all_scores[other,name].loc[ids]
                for label in ('sterol','early_sterol','late_sterol','glycolysis','TCA','fatty_acid_oxidation','lipogenesis'):
                    rows.append(['ad-minus-'+other+('_no_degraded' if drop else ''),label,name,*contrast(diff[label])])
    df=pd.DataFrame(rows,columns=['tissue','panel','scale','delta','exact_p','LOO_min','LOO_max'])
    df.to_csv('contrasts.tsv',index=False,sep='\t',float_format='%.5g')
    pd.DataFrame.from_dict(m,orient='index',columns=['up_of_16','delta','median_gene_delta','ref_025','ref_975','ref_ge_target','n_ref']).to_csv('matched.tsv',sep='\t',index_label='tissue',float_format='%.5g')

if __name__=='__main__':
    main(*sys.argv[1:])
