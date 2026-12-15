# E24 · Initial 2M checkpoint

This note preserves the initial sensitivity check. See [full-depth results](README.md) for the updated interpretation.

**The initial reads establish spliced RNA in every carrier. They leave its cell of origin unresolved.** Two carrier caput fragments land entirely inside the *Nr0b1* intron, with both mates in the expected genomic orientation. Neither directly links an intron to an exon. This distinction matters because sperm and potentially other luminal material were retained in these dissections.

## Initial two million fragment pairs per library

Each entry pools four mice per group and tissue. Column counts can overlap. Two million library pairs per animal imply eight million per row. [Exact support and strand controls](prefix/support.tsv) accompany this table.

| Sample | Sense supported | Spliced | Intronic | Exon–intron linked | Antisense supported |
|---|---:|---:|---:|---:|---:|
| Control caput | 0 | 0 | 0 | 0 | 0 |
| Carrier caput | 177 | 22 | 2 | 0 | 2 |
| Control testis | 110 | 8 | 1 | 0 | 3 |
| Carrier testis | 56 | 3 | 2 | 0 | 2 |

In carrier caput, 175 fragments had exon or splice support, reproducing [E16](../E16/README.md). Twenty distinct paired sequences support the splice. The two extra intronic fragments come from different mice and have genomic midpoints in the second and third quarters of the 2,376-base intron. Both mates of each have at least five consistent exact 31-base windows. No opposite-strand intronic support was detected. Nearby gene-free sequence contributed zero sense and four antisense fragments across 36,539 callable windows, versus 2,336 intron windows. These counts give weak evidence against uniform genomic contamination. Unannotated transcription, intron retention and transported precursor RNA remain possible.

## How informative is zero?

The [detection calculation](prefix/detection.tsv) estimates the chance of at least one exon–intron link among 177 fragments **if the link frequency transferred from a control**. The comparison is a sampling diagnostic. It cannot identify cell fractions or replace biological replication.

| Control | Linked / supported | Predictive probability |
|---|---:|---:|
| *Nr0b1*, both testis groups | 0 / 166 | 30% |
| Seven principal-cell-enriched genes, carrier caput | 39 / 1,433 | 99% pooled |
| Two abundant epithelial markers, carrier caput | 395 / 333,864 | 19% |
| Seven sperm-associated genes, carrier caput | 2 / 1,108 | 31% |

The seven matched genes vary sharply. *Zfp648* alone contributes 31 of the 39 links. *Shisa2*, with similar abundance and total intron length to *Nr0b1*, has zero links in 293 fragments. Estimated detection under each single-gene model ranges from 21% to approximately 100%. For distinct sequences directly spanning an unprocessed boundary, detection is only 53% under the pooled seven-gene model. A zero in 177 independent fragments permits a true link rate up to 1.68% at a one-sided 95% bound. Library amplification and variable splicing kinetics weaken even that idealization.

**Decision.** The strong local-transcription model that predicts precursor frequencies as high as *Zfp648* is disfavored. Low precursor frequency can accompany genuine local transcription. The informative comparison is a spatial test of intron and exon signal in identified caput epithelial nuclei, with separate luminal cells and sperm from the same segment. Restriction of mature signal to the lumen would favor transport. Robust nuclear intron foci in epithelium would favor local production.

[Methods, control selection and reproduction](METHODS.md)
