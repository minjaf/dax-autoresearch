"""Synthetic calibration, including true boundary, splice, orientation, dedup and mixed evidence."""
from tempfile import TemporaryDirectory
from pathlib import Path
import csv,gzip,math,random,subprocess
from power import power
for n in [0,1,100,1000]:
    for k,N in [(0,1),(3,300),(15,1000),(0,300),(500,500)]:
        p=1-math.prod((N-k+.5+i)/(N+1+i) for i in range(n))
        assert math.isclose(power(n,k,N),p,abs_tol=1e-10)
rng=random.Random(96)
def bases():return ''.join(rng.choices('ACGT',k=100))
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
exe=Path('./count').resolve()
with TemporaryDirectory() as tmp:
    p=Path(tmp)
    e,i,j,left,right,flank,blank=[bases() for _ in range(7)]
    with (p/'markers').open('w') as f:
        for kind,seq in zip('EIJLRA',[e,i,j,left,right,flank]):
            for off in range(12):print(seq[off:off+31],'x',kind,'chr1',off+1,file=f)
    seqs=[(e,j),(e,i),(i,blank),(left,e),(left,e),(right,i),(flank,blank),
          (rc(i),rc(e)),(e,rc(e)),(i,j)]
    for k in (1,2):
        with gzip.open(p/f'{k}.gz','wt') as f:
            for idx,(a,b) in enumerate(seqs):
                s=rc(a) if k==1 else b
                f.write(f'@r{idx}/{k}\n{s}\n+\n{"I"*100}\n')
    result=subprocess.check_output([exe,'markers','1.gz','2.gz','0'],cwd=p,text=True)
    a,b=csv.DictReader(result.splitlines(),delimiter='\t')
    assert tuple(int(a[k]) for k in ['pairs','any','P','Q','uniq_boundary','uniq_pre','J','A','EI','mixed','conflicts'])==(10,7,5,4,2,4,2,1,1,1,1),a
    assert tuple(int(b[k]) for k in ['any','P','Q','EI'])==(1,1,1,1),b
    left,right=bases(),bases()
    with (p/'markers').open('w') as f:
        for seq,pos in ((left,86193000),(right,86193300)):
            for i in range(70):
                print(seq[i:i+31],'Nr0b1','I','chrX',pos+i,file=f)
    seqs=[(right,left),(right,left),(left,right),(rc(left),rc(right))]
    for k in (1,2):
        with gzip.open(p/f'{k}.gz','wt') as f:
            for idx,(a,b) in enumerate(seqs):
                s=rc(a) if k==1 else b
                f.write(f'@r{idx}/{k}\n{s}\n+\n{"I"*100}\n')
    result=subprocess.check_output([exe,'markers','1.gz','2.gz','0'],cwd=p,text=True)
    a,b=csv.DictReader(result.splitlines(),delimiter='\t')
    assert tuple(int(a[k]) for k in ['P','positioned','positions','quart1'])==(3,2,1,2),a
    assert tuple(int(b[k]) for k in ['P','positioned','positions','quart1'])==(1,1,1,1),b
    print('calibration passed')
