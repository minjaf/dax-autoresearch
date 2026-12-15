# E24 · Does caput Nr0b1 come entirely from mature RNA?

**Full sequencing found an intronic signal in every Dax-short carrier.** Two reads spanning an intact exon–intron boundary and two additional pairs linking an exon to the intron make an exclusively mature RNA explanation less plausible. All four links came from a single animal. The evidence supports a precursor component in the extract, while the cells producing it remain unidentified.

## What changed at full depth?

The [first 2 million pairs](PREFIX.md) per library yielded only two intron-only fragments. The complete analysis includes these same fragments. Each row pools four mice. A paired fragment can support more than one check.

| Tissue and genotype | Library pairs, millions | Sense support | Spliced | Precursor-compatible | Exon–intron linked |
|---|---:|---:|---:|---:|---:|
| Caput control | 95.55 | 1 | 0 | 0 | 0 |
| Caput carrier | 94.36 | 1,809 | 211 | 29 | 4 |
| Testis control | 96.58 | 1,420 | 174 | 23 | 3 |
| Testis carrier | 96.66 | 938 | 105 | 17 | 3 |

[Nr0b1 by genotype, tissue and strand](full/support.tsv) · [Same-gene detection sensitivity](full/detection.tsv) · [Marker selection](markers.tsv) · [Methods and code](METHODS.md)

- **Mature RNA.** The 211 splice-supporting fragments include 206 distinct paired sequences after within-sample collapse. Every carrier has splice support. Total sense counts include precursor-compatible fragments, while [E21](../E21) counts exon and junction evidence with different filters. Some fragments satisfy both assays.
- **Precursor-compatible RNA.** All four carriers contributed intronic evidence. Of 29 candidate fragments, 27 paired sequences are distinct within samples. Twenty-eight pairs have concordant, inward-facing genomic placements on both mates, with 24 distinct coordinate pairs. Their midpoints span all four quarters of the intron. Excluding the mouse with all four direct links leaves 17 intron-only fragments among 1,410 total.
- **Background.** There are 21 antisense fragments at the gene, none intronic. The carrier caput data provide five sense pairs directly upstream, zero immediately downstream and zero in the more distant gene-free flanks. The corresponding antisense counts are 6, 0 and 51. The 2,376-base intron has 2,336 callable windows and the flanks 36,539. Uniform DNA carryover looks unlikely as the sole source, although unannotated RNA, retained introns and orientation leakage remain possible.

## Which comparisons are informative?

The carrier caput precursor-compatible fraction is 1.60%. The sperm-associated panel yields 30/13,252 (0.23%). The seven comparison genes enriched in principal cells yield 896/16,302 (5.50%). *Zfp648* contributes 673 of those hits. Omitting this outlier leaves 223/11,573 (1.93%). Two abundant secretory controls, *Gpx5* and *Cst11*, yield 7,169/3,939,461 (0.18%). Splicing kinetics, isoform structure and RNA stability differ across these genes. Their ratios cannot calibrate a fraction of locally produced RNA.

**The most informative comparator is the same gene in testis.** Across the two genotypes, 40 of 2,358 sense fragments are precursor-compatible (1.70%), six link intron and exon and 279 are spliced. At the carrier caput depth, transferring those proportions with Jeffreys smoothing predicts 31 precursor-compatible, five linked and 214 spliced fragments. The observations are 29, four and 211. Estimated sensitivity for at least one link rises from 30% at the initial checkpoint to 98% using full-depth data in both tissues. These are descriptive comparisons with overlapping mice and assume exchangeable fragments.

The caput pattern resembles the testicular *Nr0b1* RNA pool. [E16](../E16/README.md) argues against simple whole-organ mixing. Selective transport, immature germ cells, luminal debris, local transcription and stable intron retention can still contribute. The most informative validation would localize intronic and exonic signal together in identified epithelial nuclei, separately evaluating luminal cells and sperm from the same animal and segment. Nuclear foci restricted to carrier epithelium would favor local transcription. Signal confined to luminal material would favor transport.

[Full-depth steroid and hormone check](endocrine/README.md) updates the Leydig marker interpretation in E20.
