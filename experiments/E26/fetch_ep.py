import requests,re,concurrent.futures as cf, pathlib
def data(x):
 s,f=x
 base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE'+s[:-3]+'nnn/GSE'+s+'/suppl/'
 path=pathlib.Path(f)
 if not path.exists():
  r=requests.get(base+f,timeout=40)
  r.raise_for_status()
  path.write_bytes(r.content)
 print(f,path.stat().st_size)
with cf.ThreadPoolExecutor(3) as p:
 list(p.map(data,[('181426','GSE181426_21M3M.All.HTSeq.counts.txt.gz'),('121151','GSE121151_AR-ChIP-seq_WT-Cap.bed.gz'),('121151','GSE121151_AR-ChIP-seq_ArKI-Cap.bed.gz')]))
