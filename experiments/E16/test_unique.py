"""A small deterministic fixture for the exact-match program. Run after compiling unique.cpp."""
import gzip
from pathlib import Path
import random
import subprocess
from tempfile import TemporaryDirectory

rng = random.Random(26453)
def bases(n):
    return "".join(rng.choices("ACGT",k=n))

def reverse(s):
    return s.translate(str.maketrans("ACGT","TGCA"))[::-1]

exe = Path("./unique").resolve()
with TemporaryDirectory() as tmp:
    root = Path(tmp)
    exon, junction, duplicate, other, unspliced = (bases(31) for _ in range(5))
    genome = "N".join([exon,duplicate,other,unspliced,duplicate])
    with gzip.open(root/"genome.gz","wt") as f:
        f.write(">chr1\n"+genome+"\n")
    tx = (">tx1\n" + "N".join([exon,junction,duplicate,other,unspliced]) +
          "\n>tx2\n" + reverse(other) + "\n")
    (root/"transcripts.fa").write_text(tx)
    (root/"features").write_text("tx1 g1 A coding\ntx2 g2 B coding\n")
    lines = [f"{s} A {k} chr1 {p}" for s,k,p in [
        (exon,"E",1),(junction,"J",0),(duplicate,"E",33),(other,"E",65),(unspliced,"J",0)]]
    (root/"candidates").write_text("\n".join(lines)+"\n")
    keep = subprocess.check_output([exe,"build","candidates","features","transcripts.fa","genome.gz"],
                                   cwd=root,text=True)
    assert {r.split()[0] for r in keep.splitlines()} == {exon,junction}
    (root/"unique.tsv").write_text(keep)
    for mate,strings in [(1,[reverse(exon),exon,reverse(exon),reverse(other),reverse(duplicate)]),
                         (2,[junction,reverse(junction),other,other,duplicate])]:
        with gzip.open(root/f"r{mate}.gz","wt") as f:
            for i,s in enumerate(strings):
                f.write(f"@r{i}/{mate}\n{s.ljust(100,'N')}\n+\n{'I'*100}\n")
    rows = subprocess.check_output([exe,"count","unique.tsv","r1.gz","r2.gz","0"],
                                   cwd=root,text=True).splitlines()
    assert rows[1].split()==["0","5","0","A","2","2","1","1"], rows
    print("Passed unique, duplicate, opposite-strand, exon and splice controls.")
