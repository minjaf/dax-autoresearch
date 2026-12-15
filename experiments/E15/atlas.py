"""Pseudobulk the original Rinaldi atlas by published cell labels, avoiding per-cell inference."""
import pandas as pd, numpy as np, glob
m=pd.read_csv(glob.glob('GSE145443_meta*gz')[0],sep='\t').set_index('cell_Barcode')
cats=m['final_celltype'].copy()
cats[~cats.str.startswith('PC')]='other'
cats[cats.str.startswith('PC')]='otherPC'
cats[m.final_celltype.isin(['PC05','PC10','PC15'])]=m.final_celltype
cats[m.final_celltype.str.startswith('Basal')]='basal'
cats[m.final_celltype.str.startswith('Clear') | (m.final_celltype=='Narrow')]='clear_narrow'
labels=pd.get_dummies(cats,dtype=float)
regions=pd.get_dummies(m['sample'],dtype=float)
design=pd.concat([labels,regions],axis=1)
print(design.sum())
out=[]
for x in pd.read_csv(glob.glob('GSE145443_raw*gz')[0],sep='\t',index_col=0,chunksize=300,low_memory=False):
    assert x.columns.is_unique and set(x.columns)==set(m.index)
    out.append(pd.DataFrame(x.values @ design.loc[x.columns].values,index=x.index,columns=design.columns))
p=pd.concat(out)
p=p[~p.index.duplicated(keep=False)]
p.to_csv('atlas_counts.tsv',sep='\t')
print(p.loc[p.index.isin(['Gk','Gyk','Nr0b1','Lcn8','Crisp1','Ovch2','Etv4','Gpx5','Lcn5'])].to_string())
