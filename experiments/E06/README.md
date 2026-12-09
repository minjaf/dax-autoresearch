# Does the project marker rule recover reference supporting-like cells?

Across the six XY gonad captures at E12.5, E13.5 and E16.5 in GSE184708, 178 of the 311 author-annotated supporting-like cells expressed *Pax8* (57.2%). The E02 baseline co-expression rule recovered four (1.3%). The strict rule recovered zero. All 311 available supporting-like cells were included. The project’s zero strict calls therefore place little constraint on the abundance of this lineage.

| Stage | Author supporting-like cells | Detectable *Pax8* | E02 baseline | E02 strict |
|---|---:|---:|---:|---:|
| E12.5 | 173 | 101 | 2 | 0 |
| E13.5 | 100 | 46 | 2 | 0 |
| E16.5 | 38 | 31 | 0 | 0 |

The two original author labels were `Early Supporting Like` (4 cells) and `Late Supporting Like` (307 cells). The broad gonadal parent admitted 272/311 cells. Three of the four baseline-positive cells expressed *Pax8*. The two E12.5 baseline positives came from different captures; both E13.5 positives came from one capture. None of the 6,022 scored cells passed the strict rule.
 
| Native reference label | Scored / available | *Pax8* detected | E02 baseline |
|---|---:|---:|---:|
| Supporting Like (Early + Late) | 311/311 | 178 | 4 |
| Sertoli | 750/6,242 | 7 | 1 |
| Meson. Tubules | 37/37 | 25 | 0 |
| Mesonephric Mesenchyme | 98/98 | 11 | 0 |
| Invading Meson. | 507/1,132 | 4 | 0 |
| Surface Epithelium | 718/2,575 | 26 | 1 |
| Coelomic Epithelium | 11/11 | 0 | 0 |
 
*Pax8* alone was detected in a greater proportion of mesonephric tubule cells (25/37, 67.6%) than supporting-like cells (178/311, 57.2%). Among tubules, 18/28 expressed *Pax8* at E12.5 and 7/9 at E13.5; the reference contained zero XY tubule cells at E16.5. A solitary *Pax8* signal cannot resolve the two lineages. Counts for each of the six preparations preserve the original native label names. [Capture-level data](calibration_by_capture.tsv) · [Stage data](calibration_by_stage.tsv) · [Overall data](calibration_overall.tsv)

Mayère and colleagues used spatial and lineage evidence to show that a supporting-like lineage contributes to rete development. GEO provides transcriptomic author labels without a cell-level designation for the anatomical rete–cord junction. These results measure marker recovery within that reference label. They cannot establish anatomical specificity, developmental expansion or clinical sensitivity. Capture denotes a preparation and need not denote an independent animal. The code extracted 27 project-panel genes, including three held-out genes excluded from gating. The same E02 scoring function used per-cell log1p counts per 10,000. The two project-missing exclusion genes, *Foxl2* and *Kcnj1*, were deliberately omitted from reference scoring. [Mayère et al., 2022](https://doi.org/10.1126/sciadv.abm0972) · [GEO GSE184708](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184708)

### Reproduction

Prepare the public reference files with the fetch, selection and Matrix Market filtering commands in the [E01 protocol](../E01/README.md). Run `bash run.sh REF ../E02/e02.py WORK OUT` with Python, NumPy, pandas, SciPy and gzip. The script scores the E01 stratified selection plus otherwise missing stage-specific epithelial and mesonephric comparators. Each output group records its available and selected denominators. All 411,892,106 raw count triplets were scanned for the 155 supplementary cells. Normalization uses sums from the published full count matrix. These totals matched the separate metadata total exactly for 2,152 of 6,022 cells; the largest absolute difference was 632 UMIs. [Input diagnostics](calibration_diagnostics.json)

The combined supporting-like row overlaps the two native label rows. Use the cell counts to pool captures. Averaging their percentages weights preparations equally.
