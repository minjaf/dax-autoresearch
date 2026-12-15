# E21 · Reproduction on full-depth adult libraries

Use the authorized E09 working directory and the same M25 reference for all depths. The E09, E16 and E21 Python files must be importable there. Keep the private 23-library archive, identity key and historical data outside public version control.

1. Run [E09](../E09/README.md) for the first two million paired fragments and for all reads. The full run checks both compressed FASTQ MD5 values against the vendor manifest before Kallisto quantification. [Check the resulting pair counts](check_release.py) against the vendor's tab-separated clean-read table.
2. Run [E16](../E16/METHODS.md) for each output folder. Use the 77-row private transcription of slide DEGs and regenerate `exact_fragments.tsv` for both depths.
3. Set the environment variable `DEGRADED_ADRENAL` to the flagged control library code from the private QC record. Execute the checks below. The optional historical table has the fields `sample`, `Gk_TPM`, `Nr0b1_TPM` and `Nr0b1_estimated_fragments`. Missing historical measurements use the literal NA.

```bash
python check_release.py full Clean_stat.xls
python verify.py p2000k full
python provenance.py full original_tpm.tsv
python coding.py gencode.vM25.annotation.gtf.gz M25.fa features.tsv unique.tsv coding.tsv
python coding_counts.py p2000k
python coding_counts.py full
```

## Read depth and sample accounting

[verify.py](verify.py) checks the full expression matrix against the two-million-pair matrix using versioned gene IDs. For each mouse and tissue, it correlates log₂(TPM + 1) over all genes and calculates mean absolute error over genes with at least one full-depth TPM. Agreement measures technical sampling stability. The two input matrices share reads.

The direct assay checks identical fragment counts for both overlapping slices, 1 to 500,000 and 500,001 to 2,000,000. It then compares the pooled first 2 million with all subsequent reads. Each slice contributes its depth once per library. The same mice supply both sets. For each gene, we divide fragment support by the relevant library depth and work in log₂(fragments per million + 1). The interaction is the carrier minus control mean of the within-mouse difference between epididymis and testis. Each omission drops one mouse. Exact permutations keep the two tissues together and compare absolute differences across the 70 possible allocations of four carriers among eight males. The analysis is exploratory.

## Coding regions and paralogs

[coding.py](coding.py) starts from the E16 genomic and transcript-specific 31-mers. It retains only sequences shared by all four annotated protein-coding *Gk* coding sequences or present in the coding sequence of the single *Nr0b1* transcript. It requires a minimum Hamming distance of three from every overlapping 31-mer in the two annotated *Gk2* and *Gykl1* transcript sequences on either strand. [coding_counts.py](coding_counts.py) uses the E16 fragment counter and reports either-mate, both-mates and annotated-junction support. This check avoids untranslated regions and reduces near-paralog ambiguity. The assay cannot distinguish every possible unannotated isoform, reconstruct a complete molecule or establish protein activity.

## Cross-study and historical checks

Repeat [E15](../E15/README.md) using full/gene_tpm.tsv with the original public inputs and [E20](../E20/README.md) on the full directory for the steroid and control panels. The abundance cutoff can change signature membership slightly with read depth. [provenance.py](provenance.py) compares the available historical aggregate values and read support, and [matches.py](../E16/matches.py) checks directional agreement against the selected historical changes. The original processing and the recount use the same libraries and may use different quantification models.

## Completion checks

The 46 FASTQ files contained 58,760,548,567 compressed bytes. Pair counts ranged from 21,432,070 to 24,269,871 per library. Kallisto pseudoalignment ranged from 91.08% to 93.15%. All 23 expression profiles had their nearest held-out centroid in their labeled tissue. Full-depth versus prefix within-library Pearson correlations across all log-transformed genes ranged from .980 to .987. The median per-library absolute log₂ error among genes with full TPM ≥1 was .305 adrenal, .303 epididymis and .376 testis.

We rejected 55 paired fragments with conflicting locus assignments across all libraries. The stricter coding filter retained 900 exonic and 140 junction 31-mers for *Gk*, and 1,356 exonic and 12 junction 31-mers for *Nr0b1*. Counts are per fragment. Individual overlapping 31-mers do not add weight.

A draft depth comparison double-counted library denominators across target genes and paired unrelated genotype IDs. The reviewed implementation counts each library depth once per slice, matches exact counts by symbol and compares independent genotype groups. We verified table structure on a temporary fixture, then ran the published checks on all 23 real libraries.
