"""Read public GSE247764 without relying on spreadsheet formatting or manual column renaming."""
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import re
import numpy as np
import pandas as pd

def caput():
    with ZipFile(next(Path('.').glob('GSE247764*.xlsx'))) as z:
        strings=[''.join(a.itertext()) for a in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        rows=[]
        for ev,r in ET.iterparse(z.open('xl/worksheets/sheet1.xml')):
            if not r.tag.endswith('}row'): continue
            row=[None]*21
            for c in r:
                col=re.match('[A-Z]+', c.get('r'))[0]
                if len(col)!=1 or col>'U' or not len(c):continue
                x=c[0].text
                row[ord(col)-65]=strings[int(x)] if c.get('t')=='s' else x
            rows.append(row)
            r.clear()
    arms=['sham','BOD','contra','UOD','WT','Nell2 KO']
    assert rows[0][3:]==[f'IS-caput, {a}, rep{i}' for a in arms for i in range(1,4)]
    assert all('FPKM' in s for s in rows[1][3:])
    x=pd.DataFrame([r[3:] for r in rows[2:]],index=[r[2] for r in rows[2:]],columns=rows[0][3:]).apply(pd.to_numeric,errors='coerce')
    x=x[~x.index.duplicated(keep=False) & x.index.notna()].dropna()
    assert (x.values>=0).all()
    return x

if __name__=='__main__':
    x=caput()
    print(x.shape)
    x.to_csv('reference.tsv',sep='\t')
    print(x.reindex(['Gk','Nr0b1','Ovch2','Adam28','Lcn8','Crisp1','Gpx5','Etv4']).round(1).values)
