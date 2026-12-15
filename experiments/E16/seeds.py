"""Emit exon and splice-junction 31-mer candidates from a matching GENCODE GTF and transcript FASTA."""
import argparse
from collections import defaultdict
import gzip
import re


def fasta(path):
    key = None
    lines = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if key:
                    yield key, "".join(lines).upper()
                key, lines = line[1:].strip().split("|")[0], []
            else:
                lines.append(line.strip())
    yield key, "".join(lines).upper()


def main(gtf, transcripts, wanted):
    ann = defaultdict(list)
    with gzip.open(gtf, "rt") as g:
        for line in g:
            if "\texon\t" not in line or not any(f'gene_name "{s}";' in line for s in wanted):
                continue
            chrom, _, _, a, b, _, strand, _, fields = line.rstrip().split("\t")
            attributes = dict(re.findall(r'(\w+) "([^"]+)";', fields))
            tx, symbol = attributes["transcript_id"], attributes["gene_name"]
            ann[tx].append((chrom, int(a), int(b), strand, symbol))
    found = set()
    candidates = defaultdict(set)
    for tx, seq in fasta(transcripts):
        if tx not in ann:
            continue
        chrom, _, _, strand, symbol = ann[tx][0]
        found.add(symbol)
        pos, boundaries = [], set()
        for _, a, b, _, _ in sorted(ann[tx], reverse=(strand == "-")):
            if pos:
                boundaries.add(len(pos))
            pos.extend(range(a, b+1) if strand=="+" else range(b, a-1, -1))
        if len(pos)!=len(seq):
            raise ValueError(f"Length mismatch {tx}, {len(pos)} vs {len(seq)}")
        for i in range(len(seq)-30):
            k = seq[i:i+31]
            if set(k) - set("ACGT"):
                continue
            j = [p for p in boundaries if i < p <= i+30]
            if not j:
                candidates[k].add((symbol, "E", chrom, min(pos[i],pos[i+30])))
            elif len(j)==1 and 10<=j[0]-i<=21:
                candidates[k].add((symbol, "J", chrom, 0))
    if found != set(wanted):
        raise ValueError(f"Unmatched symbols {set(wanted)-found}")
    for k, entries in sorted(candidates.items()):
        if len(entries)==1:
            print(k,*next(iter(entries)),sep="\t")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("gtf")
    p.add_argument("fasta")
    p.add_argument("symbols",nargs="+")
    a=p.parse_args()
    main(a.gtf, a.fasta, a.symbols)
