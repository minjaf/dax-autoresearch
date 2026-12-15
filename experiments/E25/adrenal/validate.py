"""Fetal-only, public GSE291218 cross-study check using E19 gates."""
from pathlib import Path
import csv, gzip, hashlib, io, re, sys, tarfile
import h5py
import numpy as np
from scipy.sparse import csc_matrix
here=Path(__file__).resolve()
sys.path[:0]=[str(here.parents[1]),str(here.parents[2]/'E19')]
from checks import human_mask
from human import gates, PANEL, ALIASES, REFERENCE, output
from detection import rarefy

TARGET='NR0B1 GK TASL SOX9 NR5A1 GK2 GK3P ACOT9 MC2R CYP11B1'.split()
def check():
    if Path('../../.quota/STOP').exists():raise SystemExit('Guard stopped the analysis.')

def read(tar,member,mouse=False):
    with h5py.File(io.BytesIO(tar.extractfile(member).read()),'r') as h:
        f=h['matrix']
        codes=f['barcodes'][:]
        a=csc_matrix((f['data'][:],f['indices'][:],f['indptr'][:]),shape=tuple(f['shape'][:]))
        a.sum_duplicates();a.eliminate_zeros()
        t=np.asarray(a.sum(axis=0,dtype=np.int64)).ravel()
        if mouse:return codes,t
        names=f['features/name'].asstr()[:].tolist()
        ids=f['features/id'].asstr()[:].tolist()
        cols=[]
        for g in PANEL:
            opts=[i for i,s in enumerate(names) if s in {g,ALIASES.get(g)}]
            if g in REFERENCE:opts=[i for i in opts if ids[i].split('.')[0]==REFERENCE[g]]
            assert len(opts)==1,(g,len(opts))
            cols.append(opts[0])
        mt=np.asarray(a[[i for i,s in enumerate(names) if s.startswith('MT-')]].sum(axis=0)).ravel()
        assert np.max(mt)>0
        return codes,t,np.diff(a.indptr),mt,a[cols].toarray().T.astype(np.int64)

def records():
    files=Path('GSE291218_RAW.tar')
    assert files.stat().st_size==950128640
    digest=hashlib.sha256()
    with files.open('rb') as f:
        while part:=f.read(2**20):digest.update(part)
    print('sha256',digest.hexdigest(),flush=True)
    soft=gzip.open('GSE291218_family.soft.gz','rt').read()
    meta={gsm:int(re.search('fetal_adrenal_(\\d+)wpf',block)[1]) for gsm,block in
        re.findall(r'^\^SAMPLE = (GSM\d+)\n(.*?)(?=\n\^|\Z)',soft,re.M|re.S)
        if '!Sample_characteristics_ch1 = cell type: fetal' in block and
           '!Sample_characteristics_ch1 = tissue: adrenal' in block}
    assert sorted(meta.values())==[5,6,8,8,17,19]
    with tarfile.open(files) as tar:
        for gsm,week in meta.items():
            check()
            members=[m for m in tar if m.name.startswith(gsm+'_')]
            h,=[m for m in members if m.name.endswith('_filtered_feature_bc_matrix.h5')]
            bar,t,ngene,mt,x=read(tar,h)
            mm=[m for m in members if m.name.endswith('_vs_mouse_raw_feature_bc_matrix.h5')]
            assert len(mm)==int(week==5)
            use=np.ones(len(t),bool);missing=np.zeros(len(t),bool)
            if mm:use,missing=human_mask(bar,t,*read(tar,mm[0],mouse=True))
            yield gsm,week,t,ngene,mt,x,use,missing

def run():
    qc,rows=[],[]
    for gsm,week,t,ngene,mt,x,use,missing in records():
        # Primary analysis holds E19 thresholds fixed. Second permits deeper libraries.
        for rule,filt in [('E19',(ngene>200)&(ngene<4500)&(mt<.15*t)),
                          ('deep',(ngene>=2000)&(ngene<=10000)&(mt<=.25*t)&(t>=10**3.8))]:
            check()
            base=dict(gsm=gsm,wpf=week,filter=rule)
            m=filt&use
            q=dict(**base,input=len(t),missing_mouse=int(missing.sum()),human=int(use.sum()),qc=int(m.sum()))
            qc.append(q);print(q,flush=True)
            if not m.any():continue
            xt=x[m];tt=t[m]
            populations=gates(xt,'adrenal','unknown')
            z=xt[:,[PANEL.index(g) for g in TARGET]]
            for out in rarefy(z,tt,populations,TARGET,k=1000):
                pop=out['population'];g=out['gene'];mask=populations[pop]
                if not mask.any():continue
                a=xt[mask,PANEL.index(g)]
                rows.append(dict(**base,pop=pop,gene=g,cells=len(a),n1000=out['n_qualifying_cells'],
                                 detected=int(np.count_nonzero(a)),ppm=round(1e6*a.sum()/tt[mask].sum(),4),
                                 pct=round(100*np.mean(a>0),4),
                                 pct1000=round(100*out['expected_fraction_positive'],6)))
    output('samples.tsv',qc);output('detection.tsv',rows)
if __name__=='__main__':run()
