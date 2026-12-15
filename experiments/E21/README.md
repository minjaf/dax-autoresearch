# E21 · Full-depth adult RNA confirms a tissue-dependent change

**The inversion is associated with higher *Nr0b1* and lower *Gk* in proximal epididymis. Both directions reverse in testis and adrenal.** We verified the vendor MD5 of all 46 cleaned FASTQ files and matched all 547,559,141 PE100 pairs to the 23 library totals. These are the same eight adult males as [E09](../E09) and [E16](../E16). Increasing depth improves measurement precision while leaving biological sample size unchanged.

## Complete-library estimates

Each row summarizes one tissue and gene. Changes are carrier minus control means of log₂(TPM + 1). Ranges omit one mouse at a time. Every carrier fell on the same side of every control in each row.

| Tissue and gene | Control mean TPM | Carrier mean TPM | Change | Omission range |
|---|---:|---:|---:|---:|
| Epididymis · *Nr0b1* | 0.009 | 14.056 | +3.897 | +3.863 to +3.934 |
| Epididymis · *Gk* | 53.194 | 14.578 | −1.799 | −1.829 to −1.769 |
| Testis · *Nr0b1* | 12.323 | 8.170 | −0.543 | −0.605 to −0.491 |
| Testis · *Gk* | 1.061 | 3.043 | +1.003 | +0.882 to +1.175 |
| Adrenal · *Nr0b1* | 2.499 | 1.256 | −0.621 | −0.808 to −0.489 |
| Adrenal · *Gk* | 1.619 | 3.885 | +0.899 | +0.784 to +0.981 |

Each reproductive tissue had four males per genotype. The adrenal comparison used three controls and four carriers. Dropping the degraded control left two controls, with changes of −0.808 for *Nr0b1* and +0.932 for *Gk*. The original project reported adjusted P = .561 for adrenal *Nr0b1*. Small sample size, degradation and near-threshold expression constrain that inference.

Within each mouse, subtracting testis from epididymis gave a genotype difference of **+4.439 for *Nr0b1*** (+4.390 to +4.531 with omissions) and **−2.802 for *Gk*** (−2.953 to −2.690). Two of 70 mouse-label permutations reached each absolute contrast. These exploratory results describe variation across animals, with no multiplicity correction.

## Can we attribute the signal to the two genes?

Yes, including in the 501,559,141 pairs beyond the original two-million-pair prefixes. On the log₂(unique fragments per million + 1) scale, the paired interaction was **+4.854 for *Nr0b1*** and **−3.664 for *Gk***. Using only the later reads gave +4.808 and −3.680. All prefix fragments counted by [E16](../E16) reproduced exactly.

| Tissue and gene | All supported fragments | Splice junctions | Both mates, strict coding filter |
|---|---:|---:|---:|
| Epididymis · *Nr0b1* | 1 → 1,784 | 0 → 211 | 1 → 1,281 |
| Epididymis · *Gk* | 16,522 → 4,545 | 7,469 → 2,047 | 6,805 → 1,889 |
| Testis · *Nr0b1* | 1,400 → 924 | 174 → 105 | 1,062 → 699 |
| Testis · *Gk* | 140 → 744 | 93 → 400 | 89 → 320 |

Entries are pooled totals, control → carrier, across four mice in each group. Evidence classes overlap. After normalization to each library's pair count, all four contrasts separated every carrier from every control under all three checks. The strict check used only coding sequence shared across annotated coding transcripts, with at least three mismatches to every corresponding 31-base sequence from *Gk2* and *Gykl1*. In adrenal, this stricter both-mate test gave lower *Nr0b1* in 12/12 comparisons and higher *Gk* in 10/12. Adrenal *Nr0b1* junctions alone were sparse and inconsistent.

## Checks against alternative explanations

- **Earlier project analysis.** All 76 unambiguous slide-reported changes agreed in direction (31 testis, five epididymis, 40 adrenal). The direction held after every individual omission for 75/76. *Fam220a* matched two gene IDs. Magnitudes differ by pipeline. For example, historical mean control epididymis *Gk* was 80.14 TPM versus 53.19 here. Directional agreement among selected genes cannot establish genome-wide accuracy.
- **Whole-organ mixing.** The [E16](../E16/METHODS.md) markers gave upper estimates of 0.53% testis RNA in carrier epididymis and 0.056% epididymis RNA in carrier testis. Explaining *Gk* by simple mixing would require 74% and 3.8% respectively. Selective sperm cargo and altered regional composition remain open.
- **Luminal signals.** At full depth, the [E15](../E15) shared loss score across 328 genes was +0.006 (mouse permutation P = .914). Across 12 separate single-covariate models, the carrier coefficient ranged from +3.896 to +3.970 for *Nr0b1* and −1.837 to −1.767 for *Gk*. One principal-cell score strongly tracked genotype (r = −.899). The models cannot identify which cells express the genes or the causal direction of the composition change.

The data support a tissue-dependent effect of this adult mouse rearrangement. They do not establish the producing cells, a particular enhancer contact, altered enzyme activity, or the mechanism of the distinct human deletion.

[Read-level results](depth.tsv) · [Methods and reproducible checks](METHODS.md)
