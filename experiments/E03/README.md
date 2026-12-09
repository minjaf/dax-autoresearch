# E03 · Reference promoter contacts and accessibility at the mouse Gk–Nr0b1 locus

At E15.5, a consensus peak in sorted XY Sertoli cells overlaps the sole GENCODE M25 *Nr0b1* transcription start site (TSS), and a second peak overlaps four of eight distinct *Gk* TSSs. Neither E13.5 promoter-capture Hi-C export from the same study contains a scored anchor named for, or containing a TSS of, *Nr0b1*, *Gk*, or *Tasl*. These data establish reference promoter accessibility. They leave the partners of all three promoters unresolved. [Primary study](https://doi.org/10.1126/sciadv.adv1885)

| Gene | E15.5 XY Sertoli TSSs overlapping an ATAC peak | E13.5 Sertoli pairs, extended / original | E13.5 pre-granulosa pairs, extended / original |
|---|---:|---:|---:|
| *Nr0b1* | 1/1 | 0 / 0 | 0 / 0 |
| *Gk* | 4/8 | 0 / 0 | 0 / 0 |
| *Tasl* (M25 symbol *5430427O19Rik*) | 0/1 | 0 / 0 | 0 / 0 |
| *Wt1* (covered control) | 3/7 | 7 / 4 | 2 / 0 |

Counts require a CHiCAGO score of at least 5 in the indicated cell type and include promoter matches on either end. For extended-mode *Wt1*, six Sertoli pairs place *Wt1* at the bait and one at the other end. The opposite anchor overlaps XY Sertoli ATAC in five of those six and in the reverse-direction contact. Both passing pre-granulosa pairs place *Wt1* at the bait and overlap the same XY accessibility reference at their opposite ends. Every passing *Wt1* pair is cis. [Scored contact tables](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE293342)

Five of 67,100 consensus ATAC peaks intersect the mm10 interval bounded by the two genes, chrX:85,701,936–86,195,947 (0-based, half-open). The *Nr0b1* promoter peak spans chrX:86,191,617–86,193,056 and the *Gk* promoter peak spans chrX:85,776,093–85,777,417. The other three peaks have no demonstrated promoter assignment here. The 494,011-bp interval is defined from the reference genes; it is independent of any rearrangement breakpoint. [Sertoli ATAC peaks](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277646)

One interaction falls inside this interval in original-bait mode. *Samt3-201* bait 502309 contacts anchor 502311 with CHiCAGO scores of 7.577 in pre-granulosa and 0.799 in Sertoli. Its opposite anchor has zero overlaps with E15.5 XY Sertoli ATAC. Extended mode contains no interval anchors. The closest extended other-end and bait anchors are 3.693 and 3.736 Mb away, respectively. Both exports lack a scored promoter anchor for the flanking protein-coding genes *Tab3* and *Mageb4*. The published scored lists lack an exhaustive register of attempted baits, so these observations cannot distinguish unsuccessful detection from absence of probe coverage. [Capture sample and processing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8880589)

## Methods and files

We processed all 51,777 extended and 29,711 original rows separately. Both exports contain bait chromosome labels 1–9 and X; the coverage table records all labels on both sides, including other-end chromosomes 10–19. The study pooled evidence across three E13.5 Sertoli libraries or two pre-granulosa libraries when calling contacts. E15.5 XY Sertoli ATAC used three biological replicates and the published consensus retains peaks seen in at least two. The age and sex of the ATAC reference matter when interpreting the pre-granulosa comparison. [E15.5 XY ATAC metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8526895)

We matched exact transcript-derived names, including historical gene symbols, or exact strand-aware TSS points from GENCODE M25 (GRCm38). A unique bait/other-end ID pair counts once per queried gene and cell type. ATAC intersections use the anchor opposite the queried end. BED and GTF coordinate conventions were handled explicitly. Reinterpreting the undeclared contact start as one-based inclusive changed none of the queried TSS or opposite-anchor ATAC matches; raw coordinates remain in the output. The two exports use different anchor definitions and should be compared separately. No genotype-specific contacts or phenotype mechanism were measured. [GENCODE M25](https://www.gencodegenes.org/mouse/release_M25.html) · [Mouse Tasl nomenclature](https://www.informatics.jax.org/marker/MGI:1918648)

Run `python3 verify_cis.py --inputs cache --output results` with Python 3.9 or newer. The tab-separated files provide:

- `sources.tsv` — URLs, compressed input sizes, SHA-256 digests and verification time.
- `counts.tsv` and `pairs.tsv` — promoter-level counts and supporting contact IDs, scores, orientation and peak coordinates.
- `transcript_tss.tsv` and `promoter_atac.tsv` — release-specific gene names, stable IDs, strand, TSS positions and accessibility.
- `locus_atac.tsv` and `locus_anchor_coverage.tsv` — five local peaks and coverage of the reference interval in each contact mode.
- `export_coverage.tsv` and `coordinate_sensitivity.tsv` — export-wide chromosome totals and the coordinate sensitivity check.
