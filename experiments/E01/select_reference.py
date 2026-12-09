"""Select deterministic, stratified cells from six XY GSE184708 capture preparations."""
import csv, gzip, random, sys
from collections import Counter, defaultdict
from pathlib import Path

ref = Path(sys.argv[1])
def single(pattern):
    paths = list(ref.glob(pattern))
    assert len(paths) == 1, paths
    return paths[0]

def lines(path):
    with gzip.open(path,"rt") as handle:
        return [x.strip().strip('"') for x in handle]

genes = lines(single("*_genes.tsv.gz"))
barcodes = lines(single("*_barcodes.tsv.gz"))
assert len(set(barcodes)) == len(barcodes)
positions = {b:i+1 for i,b in enumerate(barcodes)}
groups = defaultdict(list)
merges = {"Interst. Prog.":"Interstitial progenitor", "Late Interst. Prog.":"Interstitial progenitor",
          "Early Supporting Like":"Supporting-like", "Late Supporting Like":"Supporting-like",
          "Surface Epithelium":"Surface/coelomic epithelium", "Coelomic Epithelium":"Surface/coelomic epithelium"}
with gzip.open(single("*_meta_data.csv.gz"),"rt") as f:
    for row in csv.DictReader(f,delimiter="\t"):
        if row["sex"]=="XY" and row["time"] in ("E12.5","E13.5","E16.5"):
            b=row[""]; lbl=merges.get(row["Annotation_R"],row["Annotation_R"])
            groups[(row["orig.ident"],row["time"],lbl)].append((positions[b],b))
stages = {g[0]:g[1] for g in groups}
assert len(stages)==6
n_group = Counter(g[2] for g,items in groups.items() if len(items)>=10)
kept = {label for label,n in n_group.items() if n>=3}
rng = random.Random(184708)
selected = []
with (ref/"reference_sampling.tsv").open("w") as o:
    o.write("capture\tstage\tlineage\tavailable\tselected\n")
    for (capture,stage,label),items in sorted(groups.items()):
        sample=rng.sample(sorted(items),min(125,len(items))) if label in kept and len(items)>=10 else []
        o.write(f"{capture}\t{stage}\t{label}\t{len(items)}\t{len(sample)}\n")
        selected.extend((idx,b,capture,stage,label) for idx,b in sample)
selected.sort()
with (ref/"selected_reference.tsv").open("w") as f:
    f.write("source_col\tbarcode\tcapture\tstage\tlabel\n")
    for row in selected: f.write("\t".join(map(str,row))+"\n")
with (ref/"reference_genes.tsv").open("w") as f:
    f.write("\n".join(genes)+"\n")
print(len(selected),"retained reference cells,",len(kept),"lineages,",len(genes),"genes defined by the source")
