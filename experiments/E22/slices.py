"""Private input only. Build header-free SAM projections from indexed BAM byte ranges."""
from pathlib import Path
import gzip
import os
import sys
import time
from urllib.request import urlopen, Request
from loci import LOCI, sam_rows


def read_ranges(url, folder):
    etag = None

    def fetch(start, end):
        nonlocal etag
        for retry in range(5):
            try:
                headers = {'Range':f'bytes={start}-{end-1}', 'Accept-Encoding':'identity'}
                with urlopen(Request(url,headers=headers),timeout=45) as r:
                    if r.status!=206:
                        raise ValueError('server must honor indexed range requests')
                    span=r.headers['Content-Range']
                    n=int(span.split('/')[-1])
                    assert span==f'bytes {start}-{min(n,end)-1}/{n}'
                    key=r.headers.get('ETag')
                    if etag is not None and etag!=key:
                        raise ValueError('BAM changed during access')
                    etag=key
                    data=r.read()
                    assert len(data)==min(end,n)-start
                    return data
            except Exception:
                if retry==4:
                    raise
                time.sleep(1+retry)

    header=fetch(0,65536)
    index=(folder/'anno_decon_sorted.bam.bai').read_bytes()
    for gene in LOCI:
        output=folder/(gene+'.sam.gz')
        tmp=output.with_suffix('.partial')
        with gzip.open(tmp,'wt') as out:
            for row in sam_rows(gene,fetch,header,index):
                out.write(row+'\n')
        tmp.replace(output)


if __name__=='__main__':
    os.umask(0o077)
    for directory in sys.argv[1:]:
        p=Path(directory)
        read_ranges((p/'bam.url').read_text().strip(),p)
