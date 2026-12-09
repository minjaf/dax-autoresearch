"""Retrieve Mayere et al. GSE184708 from GEO. Reuse an existing contiguous prefix."""
import concurrent.futures, os, sys, time, urllib.request
from pathlib import Path

base="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE184nnn/GSE184708/suppl/"
root=Path(sys.argv[1])
root.mkdir(parents=True,exist_ok=True)
for name in ("GSE184708_mayere_barcodes.tsv.gz","GSE184708_mayere_genes.tsv.gz","GSE184708_mayere_meta_data.csv.gz"):
    if not (root/name).is_file(): urllib.request.urlretrieve(base+name,root/name)
name="GSE184708_raw_counts_gonad_all_samples_XX_XY_E10_to_E16.mtx.gz"
path=root/name
if path.exists():sys.exit(0)
url=base+name
with urllib.request.urlopen(urllib.request.Request(url,headers={"Range":"bytes=0-0"}),timeout=30) as r:
    if r.status!=206:raise RuntimeError("Remote server lacks byte ranges")
    size=int(r.headers["Content-Range"].rsplit("/",1)[1])
dst=root/(name+".range")
chunk=16<<20
fd=os.open(dst,os.O_CREAT|os.O_RDWR,0o600)
os.ftruncate(fd,size)
checkpoints=root/"range_done"
checkpoints.mkdir(exist_ok=True)
prefix=root/(name+".part")
existing=prefix.stat().st_size if prefix.exists() else 0
def copy(i):
    start=i*chunk; end=min(size,start+chunk)
    done=checkpoints/str(i)
    if done.exists():return
    if end<=existing:
        with prefix.open("rb") as f:f.seek(start);data=f.read(end-start)
    else:
        for attempt in range(4):
            try:
                request=urllib.request.Request(url,headers={"Range":f"bytes={start}-{end-1}"})
                with urllib.request.urlopen(request,timeout=60) as response:
                    assert response.status==206 and response.headers["Content-Range"]==f"bytes {start}-{end-1}/{size}"
                    data=response.read()
                break
            except (OSError,TimeoutError):
                if attempt==3:raise
                time.sleep(2**attempt)
    if len(data)!=end-start or os.pwrite(fd,data,start)!=len(data):raise RuntimeError(f"Short segment {i}")
    done.touch()
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as pool:
    list(pool.map(copy,range((size+chunk-1)//chunk)))
os.close(fd)
# A separate sequential downloader may have finished first.
if not path.exists():os.replace(dst,path)
print("GEO expression file",size,"bytes")
