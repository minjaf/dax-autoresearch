def segments(p):
 import gzip
 fp = gzip.open(p,'rt') if str(p).endswith('.gz') else open(p)
 with fp as src:
  ready = False
  for l in src:
   w=l.strip().split()
   if not w:continue
   if w[0]=='chain':
    ready=(w[2]=='chrX' and w[7]=='chrX' and int(w[5])<31000000 and int(w[6])>30300000)
    if ready: _,score,t,tl,ts,a,te,q,ql,qs,b,qe,idx=w;a,b,ql=int(a),int(b),int(ql)
    continue
   if not ready:continue
   n=int(w[0])
   if a+n>30300000 and a<31000000:
    yield a,a+n,b,ql,qs,idx
   a+=n;b+=n
   if len(w)>1:a+=int(w[1]);b+=int(w[2])
def align(intervals,p='refs/locus.chain'):
 allseg=list(segments(p))
 for idx,x,y in intervals:
  for a,e,b,ql,qs,c in allseg:
   lo,hi=max(x,a),min(y,e)
   if lo>=hi: continue
   q0=b+lo-a;q1=q0+hi-lo
   if qs=='-':q0,q1=ql-q1,ql-q0
   yield idx,lo,hi,q0,q1,qs,c
