"""Audit sample QC and the count scale of embryonic DAX1 raw/X.
Usage: python audit_h5ad.py INPUT --out summary.json
INPUT is the H5AD or a staged directory with observations.tsv and raw-csr/*.npy.
"""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np


def field(g, k):
    n=g[k]
    if isinstance(n,h5py.Dataset):
        return n.asstr()[:] if n.dtype.kind in 'SO' else n[:]
    return n['categories'].asstr()[:][n['codes'][:]]


def load(path):
    keys=['mouse','total_counts','n_genes_by_counts','pct_counts_mt','doublet_score','predicted_doublet']
    if path.is_dir():
        with (path/'observations.tsv').open() as stream:
            rows=list(csv.DictReader(stream,delimiter='\t'))
        obs={k:np.array([row[k] for row in rows]) for k in keys}
        obs['predicted_doublet']=np.char.lower(obs['predicted_doublet'])=='true'
        return obs,np.load(path/'raw-csr/indptr.npy',mmap_mode='r'),np.load(path/'raw-csr/data.npy',mmap_mode='r')
    with h5py.File(path,'r') as f:
        assert f['raw/X'].attrs['encoding-type'] in ['csr_matrix',b'csr_matrix']
        return {k:field(f['obs'],k) for k in keys},f['raw/X/indptr'][:],f['raw/X/data'][:]


def audit(path):
    obs,ptr,data=load(path)
    for k in ['total_counts','n_genes_by_counts','pct_counts_mt','doublet_score']:
        obs[k]=np.asarray(obs[k],dtype=np.float64)
    result={'nonzero_entries':int(data.size),'dtype':str(data.dtype),'animals':{}}
    for mouse in sorted(set(obs['mouse'])):
        ix=np.flatnonzero(obs['mouse']==mouse)
        qc={'cells':int(ix.size),'median_obs_total_counts':float(np.median(obs['total_counts'][ix])),
            'median_obs_n_genes':float(np.median(obs['n_genes_by_counts'][ix])),
            'median_obs_mt_percent':float(np.median(obs['pct_counts_mt'][ix])),
            'n_obs_mt_percent_gt10':int(np.sum(obs['pct_counts_mt'][ix]>10)),
            'doublet_score_q95':float(np.quantile(obs['doublet_score'][ix],.95)),
            'predicted_doublet_true':int(np.sum(obs['predicted_doublet'][ix]))}
        sizes=ptr[ix+1]-ptr[ix]
        errors=[np.empty(int(sizes.sum()),dtype='float32') for _ in range(2)]
        gaps=[np.empty(len(ix),dtype='int64') for _ in range(2)]
        implied_gaps=[0,0]
        sums=np.empty(len(ix));inferred_depths=np.empty(len(ix),dtype='int64');start=0
        for j,i in enumerate(ix):
            h=np.expm1(np.asarray(data[ptr[i]:ptr[i+1]],dtype=np.float64))
            if h.size==0 or np.min(h)<=0: raise ValueError(f'Empty or nonpositive stored row {i}')
            n=obs['total_counts'][i]
            inferred=int(np.rint(10000/h.min()))
            inferred_depths[j]=inferred;sums[j]=h.sum()
            for mode,depth in enumerate([n,inferred]):
                x=h*(depth/10000);rounded=np.rint(x)
                errors[mode][start:start+h.size]=np.abs(x-rounded)
                gaps[mode][j]=int(rounded.sum()-n)
                implied_gaps[mode]=max(implied_gaps[mode],abs(int(rounded.sum())-inferred))
            start+=h.size
        diff=inferred_depths-obs['total_counts'][ix]
        qc['sum_expm1_min_median_max']=np.quantile(sums,[0,.5,1]).tolist()
        qc['inferred_depth_equals_obs']=int(np.sum(diff==0))
        qc['inferred_depth_minus_obs_min_max']=[int(diff.min()),int(diff.max())]
        for mode,label in enumerate(['obs_depth','inferred_retained_depth']):
            err=errors[mode];gap=gaps[mode]
            qc[label]={'n_entries':int(err.size),'fraction_within_0.001':float(np.mean(err<0.001)),
                'fraction_within_0.01':float(np.mean(err<0.01)),
                'p50_p95_p99_max':np.quantile(err,[.5,.95,.99,1]).tolist(),
                'row_sums_matching_obs':int(np.sum(gap==0)),
                'sum_rounded_minus_obs_range':[int(gap.min()),int(gap.max())],
                'max_abs_row_sum_minus_inferred_depth':int(implied_gaps[mode])}
        result['animals'][str(mouse)]=qc
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    args.out.write_text(json.dumps(audit(args.input),indent=2)+'\n')
