# E26 · Could shifted tissue boundaries explain the caput result?

The [student](../../rounds/05/reviews/student.md) proposed that altered transit or a rare rete-like population could mimic regulatory changes. **Mixtures of ordinary reproductive tract regions fail to reproduce the caput signal.** An unmeasured, unusually *Nr0b1*-rich population remains possible.

## Fitting positions along the tract

We used [GSE181426](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181426) counts for seven regions at three and 21 months, four replicates per region and age. Counts were scaled to CPM over 52,968 shared IDs. We held out the locus and fitted two marker halves per age, 30 enriched genes per region per half. Predictions average the four specifications and describe bulk RNA fractions.

**[Full-depth results](regional_full.tsv).** Carrier weights averaged 63% caput and 37% initial segment, versus 65% and 35% in controls.

| Caput CPM | Measured controls → carriers | Mixture prediction |
| --- | ---: | ---: |
| *Nr0b1* | 0.012 → 20.53 | 0.09 → 0.09 |
| *Gk* | 187.8 → 52.2 | 172.1 → 173.9 |

The highest reference *Nr0b1* mean is 15.6 CPM in testis. Efferent ductules have 0.17 and 0.65 CPM. Their *Gk* is high. Replacing 2% of control RNA would require about 1,026 CPM *Nr0b1* in the new source. Even if that source had no *Gk*, simple dilution would require ≥72% replacement to produce the observed *Gk* decline. This bound assumes stable RNA output in the remaining tissue.

## Calibration and caveats

We recovered 15% spikes of efferent, initial-segment or testis RNA in matched synthetic mixtures. Across ages, fitted spikes ranged from 10.8 to 20.1%. Median rank correlations for held-out caput abundance averaged .88 in controls and .86 in carriers. Correlations for genotype differences were poor (−.27 to +.14). We cannot infer subtle differences in anatomy. Predicted testis *Gk* baseline was too high. At this depth, neither caput contrast was matched in absolute magnitude by any of 500 genes nearest in average expression outside the excluded locus. [Earlier 2M-pair checkpoint](regional2.tsv)

## Anatomical checks

In [GSE159713](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159713), just one *Nr0b1* UMI occurs among 14,887 caput barcodes with ≥500 genes. *Gk* is detected in thousands. [GSE151998](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151998) has zero detected *Nr0b1* in caput. We excluded its denominator from the tally. Of its 4,961 original caput barcodes, 4,958 match the first series' caput_0, with depth correlation .872. Only eight overlap caput_1. Likely data reuse limits independence. Dropout and rare unrepresented cell populations still matter. [Checks](sc_check.tsv)

## Androgen receptor binding

The [GSE121151](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121151) WT caput peak nearest 106675 ends 494 bp upstream. The stricter combined WT calls in [GSE51106](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51106) do not reproduce this proximity. Neither WT set directly overlaps any of the ten fetal count intervals. A peak in the AR-mutant comparator overlaps 106680. This provides no direct evidence of AR binding in the Dax-short allele. [Coordinates and distances](ar.tsv)

## Reproduction

Use the [E14](../E14) atac.tsv, [E09](../E09) estimated counts, GENCODE M25 GTF and Python with pandas, NumPy, SciPy and requests. Regional weights minimize squared error scaled by the reference maximum for each marker, with nonnegative weights summing to one.

```bash
python fetch_ep.py
python mixture.py
python regional.py /path/to/full/gene_counts.tsv gencode.vM25.annotation.gtf.gz regional_full.tsv
python ar.py
python fetch_sc.py
python adult_sc.py
```
