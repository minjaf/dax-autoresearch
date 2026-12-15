"""Aggregate comparative reporter evidence without exposing locus-specific human inputs."""
from pathlib import Path
import sys, json, csv
import numpy as np
import pandas as pd
import pyBigWig, pysam
from chain import align
from collections import Counter

d=Path(sys.argv[1])
def save(data,path):
    data.to_csv(path,sep='\t',index=False,float_format='%.5g',na_rep='NA')
DNA={'D':['L%dT2DP'%k for k in range(2,8)],
     'G':['LTGP']+['L%dTGP'%k for k in range(3,8)]}
RNA={v:['LRT'+v+'P','LR3T'+v+'P'] for v in DNA}
fasta=pysam.FastaFile(str(d/'DAX.fa'))
contigs=[c for c in fasta.references if c.startswith('chrX:')]
regions=[(i,*map(int,c.split(':')[1].split('-'))) for i,c in enumerate(contigs,1)]
ref=json.load(open(d/'refs/hg38.dna.json'))
for i,x,y in regions:
    assert fasta[contigs[i-1]].upper()==ref['dna'][x-ref['start']:y-ref['start']].upper()
assert len(contigs)==14
peaks=pd.read_csv('../E03/locus_atac.tsv',sep='\t')
mappings=list(align(regions,d/'refs/hg38ToMm10.over.chain.gz'))
overlaps=[]
for j,p in peaks.iterrows():
    for i,a,b,k,h,s,c in mappings:
        left,right=max(k,p.peak_start0),min(h,p.peak_end0)
        if right<=left:continue
        m,n=(a+left-k,a+right-k) if s=='+' else (a+h-right,a+h-left)
        overlaps.append((j+1,i,m-regions[i-1][1],n-regions[i-1][1]))
assert {(p,i) for p,i,_,_ in overlaps}=={(1,6)}
mask=np.zeros(regions[5][2]-regions[5][1],dtype=bool)
for _,_,x,y in overlaps:mask[x:y]=True
assert mask.sum()==sum(y-x for _,_,x,y in overlaps)
assert mask.sum()==1285
qc=pd.read_csv(d/'summary_stats.csv').set_index('sample')
tracks={}
for path in sorted(d.glob('*.DAX.q30.bw')):
    sid=path.name.split('.')[0]
    f=pyBigWig.open(str(path));arr=[]
    for c in contigs:
        a=np.nan_to_num(f.values(c,0,f.chroms()[c],numpy=True)) if c in f.chroms() else np.zeros(fasta.get_reference_length(c))
        arr.append(a.astype('float64'))
    tracks[sid]=arr
    f.close()
for v in DNA:
    assert all(qc.loc[s,'n_ready_q30']>50000 for s in DNA[v]+RNA[v])
    assert qc.loc['LR2T'+v+'P','n_ready_q30']<1000
assert qc.loc['L2TGP','n_ready_q30']<1000
numerical=[]
for s,arr in tracks.items():
    scale=sum(a.sum() for a in arr)
    assert scale>0
    tracks[s]=[a/scale for a in arr]
    numerical.append((s,qc.loc[s,'n_ready_q30'],sum(a.size for a in arr),scale))
def regionsignal(fn):
    mat=pd.DataFrame({s:fn(v) for s,v in tracks.items()})
    out={}
    for v in DNA:
        base=mat[DNA[v]].median(axis=1)
        scores=np.log2((mat[RNA[v]]+1e-6).div(base+1e-6,axis=0))
        out[v+'1'],out[v+'3']=scores.iloc[:,0],scores.iloc[:,1]
        out[v+'min']=np.log2((mat[RNA[v]].min(axis=1)+1e-6)/(mat[DNA[v]].max(axis=1)+1e-6))
        out[v+'max']=np.log2((mat[RNA[v]].max(axis=1)+1e-6)/(mat[DNA[v]].min(axis=1)+1e-6))
    return pd.DataFrame(out)
blocks=regionsignal(lambda a:{f'block{i:02d}':t.sum() for i,t in enumerate(a,1)})
p1=regionsignal(lambda a:{'P1_aligned_bases':a[5][mask].sum()})
save(pd.concat([blocks,p1]).rename_axis('scope').reset_index(),'reporter_blocks.tsv')
bins=regionsignal(lambda a:{(i,k):t[k:k+250].sum() for i,t in enumerate(a,1) for k in range(0,len(t)-249,250)})
winners=bins[bins.Dmin>=1]
print('RNA vs six DNA, complete bins',len(bins),'robust log2>=1',len(winners),
      'also positive in second vector',sum(winners.Gmin>0),'Gmin>=1',sum(winners.Gmin>=1))
print('blocks, Pearson D1 vs D3',blocks.D1.corr(blocks.D3))
print('P1 aligned coverage',p1.to_string())
print('D vs G mean score, windows',bins[['D1','D3']].mean(axis=1).corr(bins[['G1','G3']].mean(axis=1)))
save(winners.rename_axis(['block','offset']).reset_index(),'reporter_windows.tsv')
# Sensitivity to read length, orientation and duplicate fragments. Use independent
# proper-pair midpoints; cap repeated coordinates (same reference, ends, strand)
# in a second pass. A coordinate is not a molecule or a biological replicate.
mid={}
for sid in ['LRTDP','LR3TDP','L2T2DP','L3T2DP','L7T2DP']:
    f=pysam.AlignmentFile(str(d/'mpra_bam'/(sid+'.DAX.q30.bam')))
    cnt=Counter()
    for r in f:
        if (r.is_read1 and r.is_proper_pair and not r.is_secondary and not r.is_supplementary
            and r.mapping_quality>=30 and r.reference_name in contigs and r.template_length):
            cnt[r.reference_name,min(r.reference_start,r.next_reference_start),abs(r.template_length),r.is_reverse]+=1
    f.close()
    for key,count in cnt.items():
        c,x,length,strand=key
        pos=x+length//2
        idx=contigs.index(c)+1
        values=[('P1', c==contigs[5] and 0<=pos<len(mask) and mask[pos])] + [(f'B{i:02d}_{offset}',idx==i and offset<=pos<offset+250) for i,offset in winners.index]
        for kind,wt in [('proper',count),('unique_coord',1)]:
            for st in ['both','minus' if strand else 'plus']:
                for region,hit in values:
                    if st!='both' and region!='P1':continue
                    z=mid.setdefault((kind,st,region,sid),[0,0]);z[0]+=wt;z[1]+=wt*int(hit)
summary=[]
for kind in ('proper','unique_coord'):
    for st in ('both','plus','minus'):
        for region in sorted({r for k,t,r,s in mid if k==kind and t==st}):
            shares={s:v[1]/v[0] for (k,t,r,s),v in mid.items() if k==kind and t==st and r==region}
            for dna in ('L2T2DP','L3T2DP','L7T2DP'):
                summary.append([region,kind,st,dna[:2],*(np.log2(shares[r]/shares[dna]) for r in RNA['D'])])
save(pd.DataFrame(summary,columns=['scope','weight','R1','DNA','RNA1_log2','RNA3_log2']),'reporter_midpoints.tsv')
