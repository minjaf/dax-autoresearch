"""Scan verified prefixes or entire mate pairs in the E09 directory."""
import sys,subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
from seeds24 import PANEL
B=Path(sys.argv[1])
dst=Path(sys.argv[2])
dst.mkdir(exist_ok=True)
samples=sorted(s.name for s in (B/'p2000k').iterdir() if s.is_dir() and s.name.endswith(('_t','_ep')))
assert len(samples)==16
def scan(sample):
    out=dst/(sample+'.tsv')
    if out.exists() and 'positioned' in out.read_text().splitlines()[0]:return
    limit=2000000 if dst.name=='prefix' else 0
    mates=[B/'fastq'/(sample+'_'+m+'.fq.gz') for m in ['1','2']]
    if not limit and not all(Path(str(m)+'.ok').exists() for m in mates):return
    tmp=out.with_suffix('.tmp')
    with tmp.open('w') as f:subprocess.run(['./count','passing.tsv',*mates,str(limit)],check=True,stdout=f)
    d=pd.read_csv(tmp,sep='\t')
    assert set(d.gene)==set(PANEL) and len(d)==len(PANEL)*2
    assert d.pairs.nunique()==1 and d.pairs.iloc[0]>=2000000
    assert (d.P>=d.Q).all() and (d.P+d.M==d['any']).all()
    tmp.rename(out)
    print(sample,'OK',flush=True)
with ThreadPoolExecutor(int(sys.argv[3])) as pool:list(pool.map(scan,samples))
