"""R4. No individual input is written to stdout. Usage: python audit.py figure.png /private/pdf_dir

Expected private inputs for this version: original 1600 x 900 slide 129 PNG
and the eight original assay PDFs alone in a directory. No mouse keys are
needed in public. Requires numpy, Pillow, pymupdf. C = control, D = inversion.
"""
from pathlib import Path
from statistics import mean, median, stdev
from itertools import permutations, combinations, product
from functools import lru_cache
import re, sys
import numpy as np
from PIL import Image
import fitz

def digitize(png):
    """Slide-specific point estimator. Estimate y at center column of each dot.
    The x coordinates identify positions only within each panel."""
    with Image.open(png) as im:
        assert im.size == (1600,900)
        r,g,b = np.array(im.convert('RGB'),dtype=int).transpose(2,0,1)
    colors = [(g-r>32)&(b-r>30), (r-g>32)&(r-b>30)]
    values = {}
    for label, top, height, x0, x1 in [
            ('total',60,382.6,158.5,361.5),('progressive',40,382.6,695.5,898.5),
            ('concentration_plot',100,347.7,1231.5,1434.5)]:
        panel = []
        for x,dx,n,mask in [(x0,12.88,4,colors[0]),(x1,9.53,5,colors[1])]:
            val = []
            for i in range(n):
                y = np.where(mask[210:590,round(x+i*dx)])[0]+210
                assert 9 <= len(y) <= 16 and np.ptp(y)<=16
                val.append(float((603.6-y.mean())*top/height))
            panel.append(val)
        values[label] = panel
    return values

def assays(path):
    rows = []
    for filename in sorted(Path(path).glob('*.pdf')):
        with fitz.open(filename) as pdf:
            text = ' '.join(' '.join(page.get_text() for page in pdf).split())
        animal,date = re.search(r'Кличка (\S+).*?образца: (\S+)',text).groups()
        m = re.fullmatch(r'(CONTR|ДАХ|DAX)(\d+)',animal)
        key = ('c' if m[1]=='CONTR' else 'd')+m[2]
        extracted = re.findall(r'(Эстрадиол|Прогестерон|Тестостерон(?: \(мужские особи\))?) (\S+) (\S+)',text)
        assert [item[0][:3] for item in extracted] == ['Эст','Про','Тес']
        assert [item[2] for item in extracted] == ['пмоль/л','нмоль/л','нмоль/л']
        e,p,t = [None if item[1]=='б/п' else float(item[1]) for item in extracted]
        assert p is not None
        rows.append(dict(key=key,g=key[0],date=date,P4=p,E2=e,T=t))
    assert len(rows) == len(set(r['key'] for r in rows)) == 8
    return rows

def rank_u(a,b):
    return sum((u>v)+0.5*(u==v) for u in a for v in b)

@lru_cache(None)
def u_null(n,m):
    return [sum(idx)-n*(n-1)/2 for idx in combinations(range(n+m),n)]

def test(a,b):
    assert len(set(a+b))==len(a+b)
    u = rank_u(a,b)
    mid = len(a)*len(b)/2
    return mean(abs(q-mid)>=abs(u-mid) for q in u_null(len(a),len(b)))

def holm(p):
    out = [0.]*len(p)
    prev = 0.
    for k,i in enumerate(sorted(range(len(p)),key=p.__getitem__)):
        prev = out[i] = max(prev, min(1., (len(p)-k)*p[i]))
    return out

def loomeans(a,b):
    return [(a[:i]+a[i+1:],b) for i in range(len(a))]+[(a,b[:j]+b[j+1:]) for j in range(len(b))]

def rng(seq):
    v = list(seq)
    return [round(min(v),6),round(max(v),6)]

def sperm(dots):
    p=[]
    for label,(a,b) in dots.items():
        print(label, 'C,D mean/SD', [(round(mean(g),3),round(stdev(g),3)) for g in (a,b)],
              'C>D pairs',rank_u(a,b),'of',len(a)*len(b),
              'U p',round(test(a,b),6),'LOO p',rng(test(c,d) for c,d in loomeans(a,b)),
              'D-C LOO mean',rng(mean(d)-mean(c) for c,d in loomeans(a,b)))
        p.append(test(a,b))
    print('Holm 3',np.round(holm(p),6),'if 4 or 5 with same smallest raw p',np.round([4*min(p),5*min(p)],6))
    # The earlier slide has no mouse ID. Its apparent recurrence in the
    # figure is a sensitivity analysis only, never a basis to impute linkage.
    for label,estimates in (('total',(46.4,22.6)),('progressive',(27.1,13.0))):
        reduced=[]
        for vals,est in zip(dots[label],estimates):
            hits=[v for v in vals if abs(v-est)<.2]
            assert len(hits)==1
            reduced.append([v for v in vals if v!=hits[0]])
        a,b=reduced
        print('Possible pilot excluded',label,'D-C',round(mean(b)-mean(a),2),
              'U p',round(test(a,b),6))
    def possibilities(k,offset=0):
        total,progressive = dots['total'][k], dots['progressive'][k]
        return [[100*(p+offset)/(m-offset) for p,m in zip(order,total)]
                for order in permutations(progressive)
                if all(p+offset<=m-offset for p,m in zip(order,total))]
    a,b = possibilities(0),possibilities(1)
    print('conditional progressive % C,D', rng(map(mean,a)),rng(map(mean,b)),
          'assignments',len(a)*len(b),'D-C range pp',rng(mean(y)-mean(x) for x,y in product(a,b)),
          'unadjusted U p range',rng(test(x,y) for x,y in product(a,b)))
    eps=.2
    print('D-C conditional pp, with independent +/-0.2 pp reading error',
          [round(min(map(mean,possibilities(1,-eps)))-max(map(mean,possibilities(0,eps))),4),
           round(max(map(mean,possibilities(1,eps)))-min(map(mean,possibilities(0,-eps))),4)])

def endocrine(rows):
    def get(rset,g):return sorted(r['P4'] for r in rset if r['g']==g)
    for x in ('P4','E2','T'):
        print(x,'available C,D',[sum(r[x] is not None and r['g']==g for r in rows) for g in 'cd'])
    a,b = [get(rows,g) for g in 'cd']
    print('P4 C,D means',mean(a),mean(b),'medians',round(median(a),4),round(median(b),4),'C>D pairs',rank_u(a,b),
          'U p',round(test(a,b),6),'LOO p',rng(test(c,d) for c,d in loomeans(a,b)),
          'D-C LOO mean',rng(mean(d)-mean(c) for c,d in loomeans(a,b)))
    blocks=[]
    for day in sorted(set(r['date'] for r in rows)):
        group=[r for r in rows if r['date']==day]
        c,d = [get(group,g) for g in 'cd']
        assert len(c)==len(d)==2
        print('day',len(blocks)+1,'C,D means',mean(c),mean(d),'C>D pairs',rank_u(c,d))
        blocks.append((c,d))
    assert len(blocks)==2
    def choices(c,d):
        return [(list(s),list(set(c+d)-set(s))) for s in combinations(c+d,2)]
    def stats(blocks):
        within=sum(rank_u(c,d) for c,d in blocks)
        pooled=rank_u(sum((c for c,d in blocks),[]),sum((d for c,d in blocks),[]))
        return abs(within-4),abs(pooled-8)
    obs=stats(blocks)
    null=[stats(z) for z in product(*(choices(*blk) for blk in blocks))]
    print('day-constrained enumeration',len(null),'p within-day ranks, pooled ranks',
          [round(mean(v[k]>=obs[k] for v in null),6) for k in (0,1)])
if __name__=='__main__':
    sperm(digitize(sys.argv[1]))
    endocrine(assays(sys.argv[2]))
