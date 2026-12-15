"""Recount fragments over fixed mm10 windows using the GEO Tabix linear index."""
from concurrent.futures import ThreadPoolExecutor
import gzip
from pathlib import Path
import struct
import time
from urllib.request import Request, urlopen


BASE = 'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8761nnn/'
LEFT, RIGHT = 85_700_000, 86_250_000
LIBS = [f'E{day}-{sex}-R{rep}' for day in (11,12,13) for sex in 'FM' for rep in (1,2)]


def get(url, left=None, right=None):
    headers = {} if left is None else {'Range': f'bytes={left}-{right-1}'}
    for attempt in range(4):
        try:
            with urlopen(Request(url, headers=headers), timeout=40) as response:
                if left is not None:
                    assert response.status == 206
                    assert response.headers['Content-Range'].startswith(f'bytes {left}-{right-1}/')
                data = response.read()
                if left is not None:
                    assert len(data) == right - left
                return data
        except Exception:
            if attempt == 3:
                raise
            time.sleep(1 + 2*attempt)


def offsets(data):
    while data.startswith(b'\x1f\x8b'):
        data = gzip.decompress(data)
    assert data[:4] == b'TBI\x01'
    nref, fmt, _, _, _, _, _, length = struct.unpack_from('<8i', data, 4)
    names = data[36:36+length].rstrip(b'\0').decode().split('\0')
    assert len(names) == nref
    pos = 36 + length
    for name in names:
        bins, = struct.unpack_from('<i', data, pos)
        pos += 4
        for _ in range(bins):
            _, nc = struct.unpack_from('<Ii', data, pos)
            pos += 8 + nc * 16
        n, = struct.unpack_from('<i', data, pos)
        pos += 4
        if name == 'chrX':
            linear = struct.unpack_from(f'<{n}Q', data, pos)
            # Read well past both boundaries. Exact coverage is checked below.
            first = next(x for x in reversed(linear[:(LEFT >> 14)-2]) if x)
            last = next(x for x in linear[(RIGHT >> 14)+3:] if x)
            return (first >> 16), (last >> 16) + 65536
        pos += 8*n
    raise ValueError('missing chrX')


def read_bgzf(data):
    pos = 0
    parts = []
    while pos < len(data)-18:
        assert data[pos:pos+4] == b'\x1f\x8b\x08\x04'
        size = struct.unpack_from('<H', data, pos+16)[0] + 1
        if pos+size > len(data):
            break
        parts.append(gzip.decompress(data[pos:pos+size]))
        pos += size
    return b''.join(parts).splitlines()[1:-1]


def extract(lib):
    path = Path(lib+'.local.gz')
    if path.exists():
        return
    gsm = 'GSM' + str(8761236 + 2*LIBS.index(lib))
    url = BASE + gsm + '/suppl/' + gsm + '_' + lib + '.atac_fragments.tsv.gz'
    try:
        lo, hi = offsets(get(url+'.tbi.gz'))
        data = read_bgzf(get(url, lo, hi))
        before = after = count = 0
        tmp = path.with_suffix('.part')
        with gzip.open(tmp, 'wb') as out:
            for line in data:
                if not line.startswith(b'chrX\t'):
                    continue
                _, start, end, bc, *_ = line.split(b'\t')
                if int(start) >= RIGHT:
                    after += 1
                elif int(end) <= LEFT:
                    before += 1
                else:
                    out.write(line + b'\n')
                    count += 1
        assert before and after and count
        tmp.replace(path)
        print(lib, gsm, hi-lo, count, 'ok', flush=True)
    except Exception as exc:
        print(lib, type(exc).__name__, str(exc)[:100], flush=True)
        raise


if __name__ == '__main__':
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(extract, LIBS))
