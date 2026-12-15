"""Screen archived testis fields for translated overlaps and central clearing.
No clinical classification. No field-level test of genotype. Local TIFFs required.
"""
import argparse, hashlib, itertools, json
from pathlib import Path
from collections import Counter,defaultdict

import numpy as np
from PIL import Image
from scipy import ndimage as ndi, signal

SIZE=(768,512)
def read_images(root, manifest):
    images, hashes, pixelhashes, properties, groups = [],[],[],[],[]
    for name, group in manifest:
        src=root/name
        hashes.append(hashlib.sha256(src.read_bytes()).hexdigest())
        with Image.open(src) as im:
            assert im.mode=='RGB' and im.n_frames==1 and im.size==(4248,2832)
            pixelhashes.append(hashlib.sha256(im.tobytes()).hexdigest())
            properties.append(str((im.width, im.height, im.mode,im.info.get('dpi'))))
            im.thumbnail(SIZE,Image.Resampling.LANCZOS)
            images.append(np.asarray(im.convert('L')))
        groups.append(int(group))
    return np.stack(images),hashes,pixelhashes,properties,np.asarray(groups)

def screen_overlaps(images):
    """High-pass translation search. Score NCC over the overlapping rectangle.
    A positive dy,dx is a feature in i below and to right of the same feature in j.
    """
    h,w=128,192
    small=np.array([np.asarray(Image.fromarray(a).resize((w,h),
                    Image.Resampling.LANCZOS), dtype=float) for a in images])
    small -= ndi.gaussian_filter(small, (0,3,3))
    dy,dx=np.mgrid[-h+1:h,-w+1:w]
    cross_frac=((h-abs(dy))*(w-abs(dx)))/(w*h)
    keep=cross_frac>=0.15
    dy,dx=dy[keep],dx[keep]
    def partial_energy(im):
        s=np.pad((im*im).cumsum(0).cumsum(1),((1,0),(1,0)))
        y0,x0=dy.clip(0),dx.clip(0)
        y1,x1=h+dy.clip(max=0),w+dx.clip(max=0)
        return np.sqrt(np.maximum(s[y1,x1]-s[y1,x0]-s[y0,x1]+s[y0,x0],1.e-12))
    energies = [partial_energy(im) for im in small]
    out = []
    for i,j in itertools.combinations(range(len(images)),2):
        c=signal.fftconvolve(small[i],small[j,::-1,::-1],mode='full')[keep]
        ncc=c/(energies[i]*energies[j][::-1])
        k=np.argmax(ncc)
        out.append((float(ncc[k]),i,j,int(dy[k]),int(dx[k]),
                    float(cross_frac[keep][k])))
    return sorted(out,reverse=True)

def measure(images):
    """Return central clearing fractions, peripheral clear area and local contrast."""
    y,x=np.ogrid[-255.5:256,-383.5:384]
    r=np.hypot(y,x)
    out=defaultdict(list)
    for a in images:
        b=ndi.gaussian_filter(a.astype(float),3.5)
        white=np.percentile(a,99)
        for radius in (96,128,160):
            for deficit in (6,10,14):
                out[f'center{radius}_d{deficit}'].append(np.mean(b[r<=radius]>=white-deficit))
        out['periphery'].append(np.mean(b[r>=224]>=white-10))
        out['background'].append(white)
        out['dark_reference'].append(np.percentile(a,5))
    return {name:np.asarray(v) for name,v in out.items()}

def region_summary(groups,eligible,edges,values):
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    rows,cols=zip(*edges) if edges else ([],[])
    mat=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(groups),)*2)
    _,ids=connected_components(mat,directed=False)
    for c in np.unique(ids):
        assert np.unique(groups[ids==c]).size==1, "cross-group match requires manual review"
    ans=[]
    for g in range(2):
        use=eligible&(groups==g)
        v=[np.median(values[use&(ids==c)]) for c in np.unique(ids[use])]
        ans.append((len(v), np.round(np.percentile(v,[25,50,75]),4).tolist() if v else None))
    return ans

def report(groups,files,overlap,measures):
    # Visual flags from review of randomly ordered, label-concealed contact sheets.
    # Zero-based SHA256 ranks make these stable across private manifest order.
    assert len(files)==len(set(files))==66 and np.bincount(groups).tolist()==[31,35]
    rank=np.argsort(np.argsort(files))
    eligible=~np.isin(rank,[16,64])  # interstitial vessels, single thin-wall profile of uncertain identity
    edges=[(i,j) for score,i,j,*_ in overlap if score>=.75]
    print("edges control / inversion",Counter(int(groups[i]) for i,j in edges))
    print("overlaps >= 35% area",sum(f>=.35 and score>=.75 for score,i,j,y,x,f in overlap))
    possible=[tuple(int(np.where(rank==k)[0][0]) for k in row) for row in [(5,9),(51,18)]]
    expanded=[(i,j) for score,i,j,*_ in overlap if score>=.50]+possible
    for key,v in measures.items():
        print(key, region_summary(groups,eligible,edges,v))
    v=measures['center128_d10']
    for label,use,links in [
        ('all raw',np.ones(len(groups),bool),[]),
        ('tubule fields',eligible,[]),
        ('include ambiguous',rank!=16,edges),
        ('possible serial',eligible,expanded),
        ('less peripheral space',eligible&(measures['periphery']<.20),edges),
        ('no overlap',eligible&~np.isin(np.arange(len(groups)),np.asarray(edges).ravel()),[])]:
        print(label,region_summary(groups,use,links,v))
    return edges, eligible

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest",type=Path,help="JSON array of [relative_path,0 or 1], relative to manifest")
    p.add_argument("private_dir",type=Path,help="Private output directory for QC")
    args=p.parse_args()
    d=args.private_dir
    d.mkdir(exist_ok=True,parents=True)
    ims,files,pixels,meta,groups=read_images(args.manifest.parent,json.loads(args.manifest.read_text()))
    print(len(ims),"files",len(set(files)),"distinct SHA256",len(set(pixels)),"distinct RGB",Counter(meta))
    (d/'hashed.json').write_text(json.dumps(list(zip(files,pixels))))
    overlap=screen_overlaps(ims)
    (d/'paired.json').write_text(json.dumps(overlap))
    measures=measure(ims)
    np.savez(d/'measurements.npz',**measures,group=groups)
    print("Leading translation candidates",overlap[:10])
    edges,eligible=report(groups,files,overlap,measures)
    np.savez(d/'private_check.npz', im=ims,group=groups,edges=edges,eligible=eligible)
if __name__=='__main__':
    main()
