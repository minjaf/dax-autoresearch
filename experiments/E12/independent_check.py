"""Independent control analysis using E12 private_check.npz. 
Luna worker code with orchestration additions for shifts and intensity normalization.
"""
def check(im, group, edges, eligible):
    import numpy as np
    from scipy.ndimage import gaussian_filter

    im = np.asarray(im)
    group = np.asarray(group)
    eligible = np.asarray(eligible, dtype=bool)
    n = len(im)
    if n == 0:
        return {"groups": {}, "components": 0}
    keep = eligible & np.isin(group, [0, 1])
    ids = np.flatnonzero(keep)
    if len(ids) == 0:
        return {"groups": {}, "components": 0}

    y, x = np.ogrid[:512, :768]
    r = np.hypot(y - 255.5, x - 383.5)
    center = r <= 128
    outer = (r >= 160) & (r <= 240)
    # Orchestrator addition to test sensitivity to imprecise centering.
    disks = [np.hypot(y-255.5-dy,x-383.5-dx)<=128 for dy,dx in ((0,48),(0,-48),(48,0),(-48,0))]
    vals = {}
    for i in ids:
        a = gaussian_filter(im[i].astype(float), 3.5)
        t = np.percentile(a, 99) - 10
        # High-signal area; also compare a per-field rank-based cutoff.
        rank_t = np.percentile(a, 95)
        # Affine intensity normalization on unsmoothed image to match primary white reference.
        lo, hi = np.percentile(im[i], [5,99])
        white = a >= hi-0.15*(hi-lo)
        vals[i] = (np.mean(a[center] >= t), np.mean(a[outer] >= t),
                   np.mean(a[center] >= rank_t), np.mean(a[outer] >= rank_t),
                   np.mean(white[center]), np.mean(white[outer]),
                   min(np.mean(white[mask]) for mask in disks),
                   max(np.mean(white[mask]) for mask in disks))

    parent = {int(i): int(i) for i in ids}
    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for pair in edges or []:
        i, j = map(int, pair)
        if i in parent and j in parent:
            a, b = root(i), root(j)
            if a != b:
                parent[b] = a
    comps = {}
    for i in ids:
        comps.setdefault(root(int(i)), []).append(int(i))

    out = {}
    for g in (0, 1):
        rows = []
        for members in comps.values():
            m = [i for i in members if group[i] == g]
            if m:
                rows.append(np.median([vals[i] for i in m], axis=0))
        if rows:
            z = np.median(rows, axis=0)
            out[g] = {"center_p99minus10": float(z[0]),
                      "outer_p99minus10": float(z[1]),
                      "center_p95": float(z[2]), "outer_p95": float(z[3]),
                      "center_rescaled": float(z[4]),"outer_rescaled": float(z[5]),
                      "min_shifted": float(z[6]), "max_shifted": float(z[7])}
    return {"groups": out, "components": len(comps)}

if __name__ == '__main__':
    import sys
    import numpy as np
    m = np.load(sys.argv[1])
    print(check(m['im'],m['group'],m['edges'].tolist(),m['eligible']))

