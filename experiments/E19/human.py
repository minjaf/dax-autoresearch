"""Reprocess GSE167860 filtered UMI matrices, one public library at a time."""
import csv, gzip, hashlib, io, re, tarfile
from pathlib import Path
import h5py
import numpy as np
from scipy.sparse import csc_matrix
from detection import rarefy

STOP=Path('../.quota/STOP')
TARGET='NR0B1 GK TASL SOX9 NR5A1 GK2 GK3P ACOT9'.split()
MARKERS='AMH WT1 DHH SOX8 DMRT1 PTGDS FOXL2 RSPO1 WNT4 FST KITLG STAR CYP17A1 CYP11A1 HSD3B2 INSL3 MC2R CYP11B1 SULT2A1 CYB5A CCN3 CYP21A2 CHGA TH PTPRC LST1 TYROBP AIF1 CD68 KDR PECAM1 VWF EMCN COL1A1 DCN COL3A1 DDX4 DAZL POU5F1 XIST RPS4Y1 DDX3Y KDM5D UTY'.split()
PANEL=TARGET+MARKERS
ALIASES={'TASL':'CXorf21','CCN3':'NOV'}
REFERENCE={'GK':'ENSG00000198814','NR0B1':'ENSG00000169297','TASL':'ENSG00000120280'}
def checked():
    if STOP.exists(): raise SystemExit('Stopped by guard')

def metadata():
    s=gzip.open('GSE167860_family.soft.gz','rt').read()
    meta={}
    for gsm,block in re.findall(r'^\^SAMPLE = (GSM\d+)\n(.*?)(?=\n\^|\Z)',s,re.M|re.S):
        tissue,age,sex,_=re.search(r'!Sample_title = Sample (adrenal|gonad) from (\d+)GW (male|female)(\d+)',block).groups()
        for expected in ('Sex: '+sex,'age: '+age+' gestational weeks','tissue: fetal '+tissue+' tissue'):
            assert expected in block, (gsm,expected)
        meta[gsm]=(tissue,int(age),sex[0].upper())
    assert len(meta)==18
    return meta

def readers():
    meta=metadata()
    p=Path('GSE167860_RAW.tar')
    assert p.stat().st_size==772679680
    with p.open('rb') as f:
        h=hashlib.sha256()
        while chunk:=f.read(2**20):h.update(chunk)
    assert h.hexdigest()=='01eae18797f1092f095a270440986f75ef616d4be1c42ea4600c13ea6d2bdcc2'
    with tarfile.open(p) as archive:
        for member in archive:
            checked()
            assert member.isfile() and member.name.endswith('_filtered_feature_bc_matrix.h5')
            gsm=member.name.split('_')[0]
            tissue,age,sex=meta.pop(gsm)
            with h5py.File(io.BytesIO(archive.extractfile(member).read()),'r') as f:
                a=f['matrix']
                names=a['features/name'].asstr()[:].tolist()
                ids=a['features/id'].asstr()[:].tolist()
                assert all(names.count(ALIASES.get(g,g))==1 for g in PANEL)
                idx=[names.index(ALIASES.get(g,g)) for g in PANEL]
                for g,ref in REFERENCE.items(): assert ids[idx[PANEL.index(g)]]==ref
                a=csc_matrix((a['data'][:],a['indices'][:],a['indptr'][:]),shape=tuple(a['shape'][:]))
                a.sum_duplicates()
                a.eliminate_zeros()
                t=np.asarray(a.sum(axis=0,dtype=np.int64)).ravel()
                mt=np.asarray(a[[i for i,g in enumerate(names) if g.startswith('MT-')]].sum(axis=0)).ravel()
                genes=np.diff(a.indptr)
                keep=(genes>200)&(genes<4500)&(mt<.15*t)
                x=a[idx].toarray().T.astype(np.int64)
                yield gsm,tissue,age,sex,x[keep],t[keep],len(t)
    assert not meta

def gates(x,tissue,sex):
    # No target is in a selection gate. Gated subsets enrich, and never assign all cells.
    def count(s):return (x[:,[PANEL.index(g) for g in s.split()]]>0).sum(axis=1)
    def pos(s):return count(s)>0
    immune=(count('PTPRC LST1 TYROBP AIF1 CD68')>=2)
    endo=count('KDR PECAM1 VWF EMCN')>=2
    stromal=count('COL1A1 DCN COL3A1')>=2
    germ=count('DDX4 DAZL POU5F1')>=2
    steroid=count('STAR CYP17A1 CYP11A1 HSD3B2')>=2
    clean=~immune&~endo&~germ
    support=pos('AMH')&pos('WT1 DHH SOX8 DMRT1 PTGDS')
    female=pos('FOXL2')&pos('WT1 RSPO1 WNT4 FST KITLG')
    out={'immune':immune&~endo&~steroid, 'vascular':endo&~immune&~steroid,
         'stroma':stromal&~endo&~immune&~steroid&~support&~female}
    if tissue=='adrenal':
        ad=steroid&clean
        out.update(cortex=ad, cortex_strict=ad&(count('STAR CYP17A1 CYP11A1 HSD3B2')>=3),
                   fetal_like=ad&pos('SULT2A1')&~pos('CCN3'),
                   definitive_like=ad&pos('CCN3')&~pos('SULT2A1'),
                   neuroendocrine=pos('CHGA')&pos('TH')&~steroid)
    elif sex=='M':
        nonsteroid=clean&~steroid
        out.update(support=support&nonsteroid,
                   support_no_AMH=(count('WT1 DHH SOX8 DMRT1 PTGDS')>=2)&pos('DHH SOX8 DMRT1')&nonsteroid,
                   testis_steroid=steroid&clean&~support,
                   testis_strict=steroid&clean&~support&pos('INSL3'))
    else:
        out.update(ovary_support=female&clean&~steroid, ovarian_steroid=steroid&clean&~female)
    # Sensitivity gates exclude opposing lineage signals and weak single-count anchors.
    def high(g): return x[:,PANEL.index(g)]>=2
    if tissue=='adrenal':
        protected=ad&~pos('CHGA TH PTPRC PECAM1')&high('CYP11A1')&high('STAR')
        out.update(cortex_clean=protected,
                   fetal_clean=protected&high('SULT2A1')&~pos('CCN3'),
                   definitive_clean=protected&high('CCN3')&~pos('SULT2A1'))
    elif sex=='M':
        out.update(support_clean=out['support']&high('AMH')&~pos('INSL3 CYP17A1 HSD3B2 DDX4 PTPRC PECAM1'),
                   testis_clean=out['testis_strict']&high('INSL3')&~pos('AMH SOX8 DDX4 PTPRC PECAM1'))
    return out

def output(path,rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys(),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)

def run():
    checked()
    samples,profiles,assays=[],[],[]
    for gsm,tissue,age,sex,x,t,n0 in readers():
        base=dict(gsm=gsm,tissue=tissue,gw=age,sex=sex)
        masks=gates(x,tissue,sex)
        y=x[:,[PANEL.index(g) for g in ('RPS4Y1','DDX3Y','KDM5D','UTY')]].sum(axis=1)
        samples.append(dict(**base,input=n0,qc=len(t),medianUMI=int(np.median(t)),Ypos=int((y>0).sum()),XISTpos=int((x[:,PANEL.index('XIST')]>0).sum())))
        print(samples[-1],{k:int(v.sum()) for k,v in masks.items()},flush=True)
        checked()
        r=rarefy(x[:,:len(TARGET)],t,masks,TARGET,k=1000)
        for row in r:
            pop=row['population'];g=row['gene'];mask=masks[pop];counts=x[mask,PANEL.index(g)]
            if len(counts)==0:continue
            assays.append(dict(**base,pop=pop,gene=g,cells=len(counts),positive=int(np.sum(counts>0)),
              umi=int(counts.sum()),total=int(t[mask].sum()),UMIppm=round(1e6*counts.sum()/t[mask].sum(),3),
              pct=round(100*np.mean(counts>0),3),n1000=row['n_qualifying_cells'],
              pct1000=round(100*row['expected_fraction_positive'],4)))
        for pop,mask in masks.items():
            if mask.sum()==0:continue
            profiles.append(dict(**base,pop=pop,cells=int(mask.sum()),medianUMI=int(np.median(t[mask])),
                                NR0B1_SOX9=int(np.sum(mask&(x[:,0]>0)&(x[:,3]>0))),
                                NR0B1_GK=int(np.sum(mask&(x[:,0]>0)&(x[:,1]>0))),
                                **{g:round(100*value,3) for g,value in zip(PANEL,(x[mask]>0).mean(axis=0))}))
    output('samples.tsv',samples);output('programs.tsv',profiles);output('detection.tsv',assays)
if __name__=='__main__':run()
