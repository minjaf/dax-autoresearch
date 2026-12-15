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
with cf.ThreadPoolExecutor(2) as p:
 list(p.map(data,[('159713','GSE159713_epididymis_umi_matrix.tsv.gz'),('151998','GSE151998_merged_matrix.tsv.gz')]))
