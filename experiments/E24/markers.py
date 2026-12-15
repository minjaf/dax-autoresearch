"""Report specificity and retained reference-window counts without per-mouse values."""
import pandas as pd
from seeds24 import PANEL, MATCHED, HIGH, SPERM
x=pd.read_csv('candidates_private.tsv',sep='\t',index_col='name').loc[PANEL]
x['class']=['target' if s=='Nr0b1' else 'caput' if s in MATCHED else 'abundant' if s in HIGH else 'sperm' for s in x.index]
x=x[['class','ntx','exonic','intronic','nb','carrier','PC','specific']]
x.loc["Nr0b1",["PC","specific"]]=float("nan")
m=pd.read_csv('passing.tsv',sep='\t',header=None,names=['word','name','kind','chromosome','coordinate'])
table=pd.crosstab(m.name,m.kind)
x.join(table).to_csv('markers.tsv',sep='\t',float_format='%.5g')
