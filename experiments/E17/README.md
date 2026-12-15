# E17 · A fetal supporting-cell candidate and a test of developmental timing

**The strongest state-selective interval inside the inversion is 106675** (mm10 chrX 85,827,994–85,828,350, half-open). In four normal XY pools at E12.5 and E13.5, this short interval disproportionately overlaps fragments in nuclei expressing testis supporting-cell markers. [E14](../E14/README.md) predicts that inversion moves it from 364 to 156 kb from *Nr0b1* and from 51 to 257 kb from *Gk*. The candidate long deletion removes it. Its regulatory target, action and relevance to adult tissues remain open.

## Accessibility by state

We recounted fragments in ten fixed intervals from [E14](../E14/atac.tsv) using the same barcode for RNA state and ATAC. The ratio compares the fraction of local fragments at an interval within a surrounding 550 kb window in testis-support nuclei versus the rest of that pool. R1 and R2 are independent pools of gonads within a stage. No embryos were followed longitudinally.

| XY stage | 106675 support / other fragments | 106675 ratio | 106679 ratio | 106680 ratio | *Gk* promoter ratio |
|---|---:|---:|---:|---:|---:|
| E12.5 R1 | 14 / 4 | 16.69 | 3.11 | 3.91 | 0.97 |
| E12.5 R2 | 7 / 8 | 3.73 | 0.83 | 3.12 | 0.99 |
| E13.5 R1 | 8 / 8 | 7.78 | 1.61 | 6.72 | 1.00 |
| E13.5 R2 | 11 / 7 | 11.19 | 2.82 | 4.20 | 1.10 |

- Only 6–14 distinct testis-support nuclei contribute at 106675 in each pool. The fraction of nuclei with a fragment was 3.72–14.69 times greater than in other states. Each overlapping fragment had at least one endpoint inside the interval. Normalizing by all ATAC peak counts instead of local depth gave 3.65–15.75×. Among XY-marker-concordant nuclei it gave 3.41–16.21×. Dropping *Amh* from the classifier weakened E12.5 R2 to 0.90×. The other three pools retained enrichment. This is an exploratory selection from ten intervals.
- E11.5 XY support counts at 106675 were 2 and 0. E12.5–13.5 ovarian-support local ratios were 0.62, undefined (0/0), 0.60 and 0. Different marker panels and thin counts limit any sex comparison.
- **106680**, outside the inversion and near the candidate long-deletion boundary, is enriched in testis-support nuclei in all six XY pools. It is a useful contrasting site. **106679** is the more abundant internal interval in later sorted XY data, with weaker state selectivity here. A high bulk count and enrichment in one lineage answer different questions.

## Can sampling age explain the Sox9 discrepancy?

Normal XY pseudobulk values give RNA counts per million UMIs. Each cell shows R1 / R2. The whole-pool estimate sums QC-passing nuclei.

| Stage | Support nuclei | Support *Nr0b1* | Support *Gk* | Support *Sox9* | Support *Wnt4* | Whole pool *Sox9* |
|---|---:|---:|---:|---:|---:|---:|
| E11.5 | 188 / 492 | 17.0 / 6.7 | 17.0 / 16.9 | 357 / 283 | 82.7 / 59.0 | 81 / 97 |
| E12.5 | 2295 / 987 | 3.9 / 4.4 | 16.3 / 15.4 | 151 / 177 | 31.3 / 45.9 | 54 / 71 |
| E13.5 | 171 / 679 | 3.6 / 3.4 | 17.0 / 16.4 | 233 / 148 | 24.1 / 15.2 | 51 / 38 |

At E13.5 both whole-pool *Sox9* values fall below both E12.5 values. In the support state one E13.5 pool is above both E12.5 pools and one below. Normalization to *Tbp* preserves the split in support cells. At E13.5 only four and 15 support nuclei detect *Nr0b1*. *Gk* remains higher in interstitial than support states across these four later pools. The broad precursor-like group falls from 871 / 243 nuclei at E11.5 to 10 / 53 at E13.5. Its late estimates are unstable.

**Timing alone cannot resolve the direction.** These WT reference data stop at E13.5. They illustrate how recovered populations and measurement scale can change a developmental comparison. They cannot estimate a deletion response, date the [project single-cell samples](../E04/README.md), or fill the [missing day 15 XY deletion qPCR group](../E10/README.md). The decisive comparison would hold stage, litter and dissection constant and quantify *Nr0b1*, *Gk* and *Sox9* per supporting cell together with supporting-cell fraction. In the same state, genotype-matched accessibility and promoter-contact measurements would distinguish loss of a regulatory element from a change of neighbors.

## Audit and reproduction

[Methods and source checks](methods.md) · [Pool QC](sex_qc.tsv) · [Barcode sex markers](barcode_check.tsv) · [RNA and detection counts](rna.tsv) · [Sex sensitivity](sensitivity.tsv) · [Fragment counts](fragments.tsv) · [State ratios](enrichment.tsv) · [Marker sensitivity](robustness.tsv)
