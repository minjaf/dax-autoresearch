"""Check the bias from selecting extreme stages on the same reference images."""
import numpy as np
from reference import read, check, write

def run():
    check()
    profiles,sets=read()
    rows=[v for k,v in sorted(profiles.items()) if k in sets['native']]
    stage=np.asarray([v[0] for v in rows])
    thresholds=dict(center=.1478,center96=.1759,center160=.1097,rescaled=.1319,brightest=.0956,periphery=.0031)
    data=np.asarray([[v[1][k] for k in thresholds] for v in rows])
    rng=np.random.default_rng(25)
    train=[];test=[]
    for j in np.unique(stage):
        check()
        vals=data[stage==j]
        n=len(vals)
        ix=np.argsort(rng.random((5000,n)),axis=1)
        tr=vals[ix[:,:n//2]];te=vals[ix[:,n//2:]]
        train.append(np.median(tr,axis=1))
        test.append(np.median(te,axis=1))
    train=np.stack(train);test=np.stack(test)
    sample,metric=np.indices(train.shape[1:])
    # Select maximal and minimal stage medians in one half, hold their order fixed in the other.
    heldout=test[train.argmax(0),sample,metric]-test[train.argmin(0),sample,metric]
    out=[]
    for i,(k,cut) in enumerate(thresholds.items()):
        x=heldout[:,i]
        row=dict(metric=k,repeats=len(x),positive=int((x>0).sum()),reaches_E12=int((x>=cut).sum()),
                 q25_pp=round(np.percentile(x,25)*100,3),median_pp=round(np.median(x)*100,3),
                 q75_pp=round(np.percentile(x,75)*100,3))
        print(row);out.append(row)
    write('holdout.tsv',out)
if __name__=='__main__':run()
