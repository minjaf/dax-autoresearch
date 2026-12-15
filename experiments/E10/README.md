# E10 · Can the embryonic qPCR series establish a delayed Sox9 response?

**The early plates support lower XY Nr0b1 at local day 14 as a lead. They cannot test the proposed next-day Sox9 decrease in XY embryos.** In the recovered day 15 plate all three XY samples are controls. Later plots contain XY deletion observations, but the records do not yet link points to unique embryos across runs. The ordering of the two effects remains unproven.

## Initial plate results

One April workbook per day supplied 452 well records. The genotype register matched 52 stage-specific specimen codes after collapsing one split sample. One day 14 deletion specimen had uncertain sex and was omitted from sex-specific estimates. For the embryonic series Dax+ denotes a long deletion. Adult inversion animals are a separate comparison.

| Local day | XY deletion / control | Nr0b1 | Sox9 | Wnt4 |
|---|---|---:|---:|---:|
| 11 | 2/5 for Nr0b1 and Wnt4 | +0.09 | insufficient | +0.26 |
| 12 | 3/3 | −0.85 | −0.47 | +0.38 |
| 13 | 4/2 for Nr0b1, 2/2 for other targets | +0.19 | −1.09 | +0.25 |
| 14 | 2/2 | −1.68 | +0.53 | +0.25 |
| 15 | 0/3 | unavailable | unavailable | unavailable |

Values are deletion minus control in mean **Tbp Cq − target Cq**. Both technical wells must be numeric for both genes. A positive contrast means greater expression relative to Tbp. At day 14, the estimated Nr0b1 ratio is 0.31 assuming equal doubling. Leaving out each embryo in turn gives −2.34 to −1.03 cycles. One deletion pair differed by 3.87 cycles and one control Sox9 pair differed by 1.06. Excluding pairs >1 cycle apart or with either Cq ≥35 leaves 1/2 and 2/1 respectively. Day 14 Tbp itself differs by +0.40 cycles, accounting for much of the apparent Sox9 increase. No genotype contrast had an exact two-sided permutation p below 0.10.

In WT, XY samples have higher Sox9 and lower Wnt4 than XX samples on every day from 12 to 15. This internal check distinguishes the broad sex programs. The WT Nr0b1 sex difference over the same days is small on these initial plates (−0.33 to −0.04 cycles). The workbooks contain no independent reference gene. No-template controls amplified late for Nr0b1 on days 13–15 and for Tbp and Sox9 on day 15. Day 11 lacks no-template controls and seven of twelve Sox9 pairs are incomplete.

## Expanded evidence and staging

The later lab presentation (plots 115–118, statistics 123) combines multiple runs. Its reported contrasts use the following numbers of observations.

| Local day | Gene | Stratum | Deletion / control in plot | Deletion / control in ID register | Reported p | Reported adjusted p |
|---|---|---|---|---|---:|---:|
| 14 | Nr0b1 | XY | 10/18 | 5/9 | .018 | .106 |
| 15 | Sox9 | XY | 5/9 | 3/8 | .042 | .126 |
| 15 | Sox9 | XX | 8/16 | 7/11 | .038 | .126 |

These p values are transcribed. Different inventories, added embryos and repeated measurements could all change denominators. A register summary also lists 37 day 15 samples, while its ID tab has 29. The plots show a possible Sox9 decrease in both sexes. Male specificity needs a genotype-by-sex interaction. The earlier workbooks may overlap the plotted series, so they cannot count as an independent replication.

The team's clock places day 12 near E11.5 and days 14–15 near E13.5–14.5. Day 11 used body fragments and the day 12 inventory includes gonads with and without mesonephros. The [four single-cell specimens](../E04/README.md) have different identifiers, and their collection is variously described as day 15 and E15.5. Timing, dissection, cell recovery and normalization all remain plausible contributors to opposite Sox9 directions. The planned four-library embryo bulk pilot used a selection strategy favoring contrasting Sox9 measurements. Confirm the actual selection and final library identities before interpreting that pilot. It cannot currently validate the magnitude or frequency of the effect.

**Decisive follow-up.** Reconcile animal, litter, tissue, side, stage and plate for every run. In unselected littermates across the overlapping developmental interval, compare intact-gonad RNA, per-Sertoli signal and Sertoli proportion from matched specimens. Use independent reference genes and balance genotypes within runs. A shift within matched Sertoli cells supports a regulatory effect. A bulk-only shift explained by changing cell fractions supports composition. Test the temporal interaction directly.

## Reproduction

[Quality counts](quality.tsv) include all specimens. [Contrasts](contrasts.tsv) include separate XY and XX genotype effects and WT XY minus XX controls. Blank estimates indicate fewer than two specimens in either arm. Leave-one ranges describe sensitivity. Exact label permutations assume exchangeable specimens, which litter information cannot currently confirm. Benjamini–Hochberg correction is separate for genotype comparisons and WT sex controls within each QC rule. The paired rule gave 25 genotype tests (minimum q 0.83), the strict rule 22 (minimum q 0.99).

Run `python3 analyse.py wells.tsv output_dir` with NumPy and pandas. The privately held input has one tab-delimited row per well with columns `day plate animal aliquot sex genotype gene well cq ntc`. Day is the integer lab day. Sex is XY, XX or ?, genotype is del, wt or ?, and ntc is 0 for specimen or 1 for no-template control. Keep failed Cq blank. Use one initial plate per day. Average technical duplicates per gene and aliquot, then average the matched differences within specimen. The script rejects multiple sample plates per day to avoid pooling runs without a batch model.
