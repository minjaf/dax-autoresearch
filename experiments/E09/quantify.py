"""Quantify mouse PE100 libraries on reproducible read prefixes or verified full pairs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import time

SAMPLES = sorted(
    f"{animal}_{tissue}"
    for animal in ("c4", "c5", "c8", "c9", "d6", "d7", "d10", "d11")
    for tissue in ("ad", "ep", "t") if (animal, tissue) != ("c4", "ad")
)


def extract(mates, count, tmp):
    """Confirm mate alignment and PE100 length, then record deterministic prefix hashes."""
    names = [tmp / f"mate{i}.fq" for i in (1, 2)]
    digests = [hashlib.sha256(), hashlib.sha256()]
    with (gzip.open(mates[0], "rb") as r1, gzip.open(mates[1], "rb") as r2,
          names[0].open("wb") as w1, names[1].open("wb") as w2):
        for i in range(count):
            a = r1.readline()
            b = r2.readline()
            if not a.endswith(b"/1\n") or not b.endswith(b"/2\n") or a[:-3] != b[:-3]:
                raise ValueError(f"Unmatched reads at pair {i}")
            for reader, header, writer, digest in [(r1, a, w1, digests[0]), (r2, b, w2, digests[1])]:
                seq, sep, qual = reader.readline(), reader.readline(), reader.readline()
                if not (len(seq) == len(qual) == 101 and sep == b"+\n"):
                    raise ValueError(f"Unexpected FASTQ record at {i}")
                record = header + seq + sep + qual
                writer.write(record)
                digest.update(record)
    return names, [d.hexdigest() for d in digests]


def quantify(sample, args):
    if args.stop_file and args.stop_file.exists():
        return
    mates = [args.fastq / f"{sample}_{i}.fq.gz" for i in (1, 2)]
    target = args.output / sample
    if (target / "validated.json").exists():
        saved = json.loads((target / "validated.json").read_text())
        if (saved["prefix"], saved["strand"]) != (args.pairs, args.strand):
            raise ValueError("Use a different output directory for changes in depth or strand")
        return
    if not args.pairs:
        for path in mates:
            with path.open("rb") as f:
                md = hashlib.file_digest(f, "md5").hexdigest()
            if not any(md == line.split()[0] and line.split()[-1].endswith("/" + path.name)
                       for line in args.manifest.read_text().splitlines() if line.strip()):
                raise ValueError(f"Invalid MD5 {path.name}")
    with tempfile.TemporaryDirectory(dir=args.output) as stage:
        tmp = Path(stage)
        reads, sha = extract(mates, args.pairs, tmp) if args.pairs else (mates, [])
        results = tmp / "result"
        command = [str(args.kallisto.resolve()), "quant", "--plaintext", "-t", str(args.threads),
                   "-i", str(args.index), f"--{args.strand}-stranded", "-o", str(results),
                   *map(str, reads)]
        with (tmp / "quant.log").open("w") as log:
            proc = subprocess.Popen(command, stderr=log, stdout=log)
            while proc.poll() is None:
                if args.stop_file and args.stop_file.exists():
                    proc.terminate()
                    proc.wait()
                    return
                time.sleep(2)
        if proc.returncode != 0:
            raise RuntimeError((tmp / "quant.log").read_text()[-500:])
        info = json.loads((results / "run_info.json").read_text())
        if args.pairs and info["n_processed"] != args.pairs:
            raise ValueError("Unexpected number of pairs")
        summary = {"prefix": args.pairs, "sha256": sha, "strand": args.strand,
                   "n_processed": info["n_processed"], "n_pseudoaligned": info["n_pseudoaligned"]}
        (results / "validated.json").write_text(json.dumps(summary))
        (tmp / "quant.log").rename(results / "quant.log")
        results.rename(target)
        print(sample, info["n_processed"], info["p_pseudoaligned"], time.strftime("%T"), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fastq", type=Path, default=Path("fastq"))
    parser.add_argument("--manifest", type=Path, default=Path("md5.txt"))
    parser.add_argument("--kallisto", type=Path, default=Path("kallisto/kallisto"))
    parser.add_argument("--index", type=Path, default=Path("M25.idx"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--pairs", type=int, default=0)
    parser.add_argument("--strand", choices=("fr", "rf"), required=True)
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--samples", nargs="+", choices=SAMPLES, default=SAMPLES)
    parser.add_argument("--stop-file", type=Path)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(lambda sample: quantify(sample, args), args.samples))
