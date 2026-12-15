"""Test whether ordinary variation over annotated stages could rival the E12 proxy.
Uses STSP as a reference only. There is no prediction on project images.
"""
from pathlib import Path
import csv,io,hashlib,tarfile,re,sys
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from checks import mix

def check():
    if Path('../../.quota/STOP').exists(): raise SystemExit('Guard stopped the analysis.')
def write(name,rows):
    with open(name,'w',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys(),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)
def measurements(im):
    # Project scale from one 20-um bar spanning ~260 native pixels.
    # STSP is 0.170635 um/pixel. Center crop to approximately 327 x 218 um.
    assert im.size==(2040,1536) and im.mode=='RGB'
    p=im.crop((63,130,1977,1406))
    p.thumbnail((768,512),Image.Resampling.LANCZOS)
    a=np.asarray(p.convert('L'),dtype=float)
    assert a.shape==(512,768)
    b=gaussian_filter(a,3.5)
    y,x=np.ogrid[-255.5:256,-383.5:384]
    r=np.hypot(y,x)
    lo,hi=np.percentile(a,[5,99])
    return dict(
        center=np.mean(b[r<=128]>=hi-10),
        center96=np.mean(b[r<=96]>=hi-10),
        center160=np.mean(b[r<=160]>=hi-10),
        rescaled=np.mean(b[r<=128]>=hi-.15*(hi-lo)),
        brightest=np.mean(b[r<=128]>=np.percentile(b,95)),
        periphery=np.mean(b[r>=224]>=hi-10))
def read():
    p=Path('datasets.tar.gz')
    assert p.stat().st_size==1381674085
    found={};hashes=set();splits={};small=set()
    with tarfile.open(p,'r|gz') as tar:
        for m in tar:
            check()
            if not m.isfile():continue
            path=Path(m.name)
            if path.parent.name=='split_list' and path.suffix=='.txt':
                splits[path.stem]=set(Path(line.strip()).name for line in tar.extractfile(m).read().decode().splitlines() if line.strip())
            if path.parent.name!='images' or path.suffix.lower() not in ('.tif','.tiff'):continue
            match=re.search(r'(?:^|_)(\d+)-(\d+)$',path.stem)
            assert match, path.name
            stage=int(match[1]);assert 1<=stage<=12
            with Image.open(io.BytesIO(tar.extractfile(m).read())) as im:
                d=hashlib.sha256(im.tobytes()).digest()
                if d in hashes:continue
                hashes.add(d)
                if im.size==(1360,1024):
                    small.add(path.name)
                    im=im.resize((2040,1536),Image.Resampling.LANCZOS)
                found[path.name]=(stage,measurements(im))
    print('Unique RGB images',len(found),'split sizes',{k:len(v) for k,v in splits.items()})
    test=splits['test']
    print('matched test',sum(name in test for name in found))
    used=splits['train']|splits['validation']
    return found,{'native':set(found)-small,'include_resized':set(found),
                  'native_without_examples':test-used-small}

def run():
    check();found,selection=read()
    thresholds=dict(center=.1478,center96=.1759,center160=.1097,
                    rescaled=.1319,brightest=.0956,periphery=.0031)
    by_stage=[];out=[]
    for mode in selection:
        profiles=[v for k,v in sorted(found.items()) if k in selection[mode]]
        stage=np.asarray([v[0] for v in profiles])
        variants=np.unique(stage)
        if len(variants)<2:continue
        print(mode,'stage counts',np.bincount(stage))
        for name,threshold in thresholds.items():
            check()
            data=np.asarray([v[1][name] for v in profiles])
            medians=[]
            for j in variants:
                a=data[stage==j]
                quart=np.percentile(a,[25,50,75])
                medians.append(quart[1])
                by_stage.append(dict(set=mode,metric=name,stage=j,n=len(a),q25=round(100*quart[0],3),
                    median=round(100*quart[1],3),q75=round(100*quart[2],3)))
            median_span=float(np.ptp(medians))
            vals=mix(stage,data,n1=22,n2=24,targets=10000,seed=25)
            result=dict(set=mode,n=len(data),metric=name,stages=len(variants),
                minimum_stage_count=min(int((stage==j).sum()) for j in variants),
                low_stage=variants[np.argmin(medians)],high_stage=variants[np.argmax(medians)],
                stage_span_pp=round(100*median_span,3),E12_pp=round(100*threshold,3),
                reaches_E12=int(median_span>=threshold),uniform_median_pp=round(100*np.median(vals),3),
                uniform_q95_pp=round(100*np.percentile(vals,95),3),
                uniform_count_ge=int(np.sum(vals>=threshold)),draws=len(vals))
            print(result,flush=True);out.append(result)
    write('stages.tsv',by_stage);write('calibration.tsv',out)
if __name__=='__main__':run()
