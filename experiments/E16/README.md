# E16 · Does the reciprocal *Nr0b1* and *Gk* signal survive direct read checks?

> [Full-depth fragment counts and coding checks](../E21) now cover all 23 libraries. [E24](../E24) separately tests for precursor RNA.

**Yes, at the 2-million-pair checkpoint.** Eight adult Dax-short mice provided paired testis and epididymis samples. The first 2 million paired fragments from each of the 23 adult libraries extend [E09](../E09/README.md). All reanalyses here concern the same cohort.

## Direct sequence evidence

Each entry is the pooled number of supported paired fragments across **four controls → four inversion carriers**, with 8 million pairs per group per tissue. The columns are overlapping checks.

| Tissue and gene | Either mate | Both mates | Junction-spanning |
|---|---:|---:|---:|
| Testis · *Nr0b1* | 109 → 54 | 108 → 54 | 8 → 3 |
| Testis · *Gk* | 13 → 62 | 13 → 60 | 8 → 33 |
| Epididymis · *Nr0b1* | 0 → 175 | 0 → 173 | 0 → 22 |
| Epididymis · *Gk* | 1,330 → 370 | 1,312 → 363 | 593 → 149 |

All four carrier epididymides had splice-junction support for *Nr0b1*. At both the either-mate and both-mates thresholds, every carrier ranked on the same side of every control for each of the four contrasts. Junction-only evidence for testicular *Nr0b1* is sparse. The abundant testis paralogs *Gk2* (5,701 → 5,762) and *Gykl1* (4,198 → 4,112) changed little. Their M25 transcripts are single-exon.

For each mouse we subtracted testis from epididymis on the log₂(unique fragments per million + 1) scale. The inversion–control difference was **+5.41 for *Nr0b1*** and **−3.59 for *Gk***. Omitting one mouse at a time gave +5.25 to +5.56 and −3.76 to −3.24. Both directions persisted in the initial 500,000 and the next 1,500,000 pairs separately. Kallisto gave +4.95 and −3.42 on the analogous log₂(TPM + 1) scale. Two of 70 genotype permutations reached each observed absolute contrast, the minimum two-sided value. These are exploratory checks.

## Competing explanations

- **Whole-organ RNA mixing.** We held out the locus and selected the 20 most abundant tissue-enriched markers in controls per organ. Crediting all recipient marker signal to the other organ, and using the lowest donor panel abundance, gave model-based upper estimates of 0.52% testis RNA in carrier epididymis and 0.055% epididymis RNA in carrier testis. A mixture of the two control profiles would require 74.6% and 6.3%, respectively, to explain *Gk*. Epididymal *Nr0b1* exceeded the control testis mean. Selective sperm RNA, altered cell composition and sampling of different segments remain possible.
- **Adrenal.** Direct *Gk* support increased from 5.17 to 10.25 fragments per million and remained higher after excluding the degraded control (5.50 to 10.25). *Nr0b1* support was sparse (2.50 to 1.75). Two nondegraded controls limit inference.
- **Same-library processing comparison.** Of 77 slide-reported changes, 76 had a unique M25 symbol match. *Fam220a* mapped twice. Direction agreed for 30/31 testis, 5/5 epididymis and 39/40 adrenal changes. All 10 reported adrenal sterol genes increased under every single-mouse omission, including after exclusion of the degraded control. This selected list cannot estimate genome-wide specificity or validate adjusted P values.

**Interpretation.** The processing checks favor a tissue-specific change in local transcription over a paralog-assignment artifact or gross whole-organ mixing. Determining the expressing cells, promoter contacts, enzyme activity and relevance to the distinct human deletion requires additional evidence.

[Methods and reproduction](METHODS.md)
