# E19 · Human fetal gonad and adrenal reference

**NR0B1 RNA is detectable in both the fetal testis supporting population and the adrenal cortex.** In this reference it is more consistently enriched in adrenal steroidogenic cells. The data put both tissues in scope for a regulatory mechanism. They cannot show if a rearrangement raises, lowers or redistributes expression in an affected person.

## Reference map

Median observed percent of cells with ≥1 UMI across eligible libraries, with each library weighted equally. Marker gates do not use any of these four genes. Cells are descriptive totals across libraries.

| Population | Libraries | Cells | NR0B1 | SOX9 | GK | TASL |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Male AMH+ supporting | 4 | 2,866 | 9.22 | 40.35 | 5.29 | 0 |
| Female FOXL2+ supporting | 4 | 5,066 | 10.52 | 9.19 | 10.76 | 0 |
| Adrenal steroidogenic | 10 | 12,751 | 27.61 | 4.20 | 10.24 | 0.11 |
| Immune-enriched, both tissues | 18 | 14,044 | 1.65 | 1.19 | 8.34 | 23.74 |
| Vascular, both tissues | 18 | 14,452 | 1.45 | 1.47 | 3.00 | 0 |

**Timing.** Expected NR0B1 detection at exactly 1,000 UMIs per cell in male supporting cells was 4.11%, 2.15%, 1.14% and 2.02% at gestational weeks 7, 9, 10 and 13. The first estimate uses only 52 cells. A gate omitting AMH reduced this early estimate to 2.48%. There is one male gonad library per week. Timing, donor, capture and changing cell composition are confounded. Early steroidogenic gonad profiles also lack clear Leydig specificity. Only weeks 10 and 13 had ≥25 depth-eligible cells in the additional INSL3-positive gate.

**Joint detection.** NR0B1 and SOX9 were both observed in 131/2,866 supporting-cell barcodes, with 5, 54, 45 and 27 dual positives at weeks 7, 9, 10 and 13. Requiring ≥2 AMH UMIs and removing mixed-lineage profiles retained 101 dual positives across weeks 9–13. Only five cells passed the stricter gate at week 7. This supports examining both transcripts in the same lineage. Ambient RNA and doublets remain possible. Joint RNA detection cannot establish direct regulation.

**Adrenal programs.** After depth normalization NR0B1 and GK each exceeded same-library vascular and stromal detection in 10/10 adrenal samples under both broad and stricter steroidogenic gates. Both transcripts were detected in 680/12,751 cortical barcodes. Comparing SULT2A1+ CCN3− with CCN3+ SULT2A1− steroidogenic profiles, NR0B1 was higher in 9/10 and GK in 10/10. With stronger marker requirements and mixed-lineage exclusions, the corresponding counts fell to 3/5 and 5/5 eligible comparisons. The NR0B1 zone ranking is sensitive to cell selection. These markers enrich for fetal-like and definitive-like programs without spatially assigning a zone. [Independent human adrenal atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC10443814/).

**Mechanistic limits.** The gene-level matrices contain GK (ENSG00000198814) and separate GK2 and GK3P rows. In the cortical gate 1,405 cells detected GK, zero GK2 and three GK3P. Alignment uniqueness remains unresolved without read-level evidence. Broad GK transcription warrants direct assays of enzyme activity and glycerol handling separately from adrenal reserve. TASL (CXorf21) is concentrated in an immune-enriched population. A tissue-level TASL difference could reflect cell mixture. RNA alone establishes neither steroid output nor enzyme activity.

## Provenance and checks

[Wang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9713933/) report consented elective terminations, ultrasound-validated gestational age and sex by anatomy or SRY testing. The [GSE167860](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167860) sample records cover gestational weeks 7, 9, 10, 13 and 14. The design text starts at 6, but no week-6 library was deposited. GEO provides neither a definite donor pairing map nor a clear account of pooling. No cross-organ pairing, clinical phenotype, normal karyotype, or exact human-to-mouse age conversion was assumed. The Y-transcript check agreed with the assigned sex at library level. XIST detection was inconsistent in female libraries.

The 18 filtered 10x matrices (Cell Ranger 3.1.0, GRCh38) contain 194,947 barcodes. Applying the stated >200 and <4,500 detected genes and <15% mitochondrial UMIs retained 78,566 adrenal and 58,125 gonadal cells. The paper reported 75,482 and 53,508. The additional exclusions could not be reconstructed from these files. Treat this as an independent marker-based analysis. No author cell labels, genotype model or cell-level significance tests were used.

## Reproduction

From a working directory containing [GSE167860_RAW.tar](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/GSE167860/suppl/GSE167860_RAW.tar) and [GSE167860_family.soft.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/GSE167860/soft/GSE167860_family.soft.gz), run the following scripts with NumPy, SciPy and h5py.

1. [detection.py](detection.py) checks the exact hypergeometric detection calculation against every combination for library sizes 1–31. Review caught and corrected a numerator error in the initial worker draft before analysis.
2. [human.py](human.py) checks archive integrity and sample metadata, then writes [sample QC](samples.tsv), [marker profiles](programs.tsv) and [per-gene detection](detection.tsv). Marker profiles are percentages except counts, metadata and the two dual-detection columns. Gates can overlap and cannot estimate population fractions.
3. [summary.py](summary.py) computes [library medians](summary.tsv) for populations containing ≥25 cells with ≥1,000 UMIs in a library. The “above” columns count libraries with higher standardized detection than a matched reference population among eligible pairs.
