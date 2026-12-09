# Does the project marker rule recover reference supporting-like cells?

Across the six XY gonad captures at E12.5, E13.5 and E16.5 in GSE184708, 178 of the 311 author-annotated supporting-like cells expressed *Pax8* (57.2%). The E02 baseline co-expression rule recovered four (1.3%). The strict rule recovered zero. All 311 available supporting-like cells were included. The project’s zero strict calls therefore place little constraint on the abundance of this lineage.

| Stage | Author supporting-like cells | Detectable *Pax8* | E02 baseline | E02 strict |
|---|---:|---:|---:|---:|
| E12.5 | 173 | 101 | 2 | 0 |
| E13.5 | 100 | 46 | 2 | 0 |
| E16.5 | 38 | 31 | 0 | 0 |

The two original author labels were `Early Supporting Like` (4 cells) and `Late Supporting Like` (307 cells). The broad gonadal parent admitted 272/311 cells. Three of the four baseline-positive cells expressed *Pax8*. Among sampled author-annotated Sertoli cells, 7/750 expressed *Pax8* and 1/750 met the baseline rule. Among sampled surface epithelial cells, the counts were 26/718 and 1/718. The broad parent gate, baseline co-expression rule and strict rule are separate columns in the output tables.

Mayère and colleagues used spatial and lineage evidence to show that a supporting-like lineage contributes to rete development. GEO provides transcriptomic author labels without a cell-level designation for the anatomical rete–cord junction. These results measure marker recovery within that reference label. They cannot establish anatomical specificity, developmental expansion or clinical sensitivity. Capture denotes a preparation and need not denote an independent animal. The 27 measured project-panel genes were scored identically in both datasets after per-cell normalization to log1p counts per 10,000. The two project-missing exclusion genes, *Foxl2* and *Kcnj1*, were deliberately omitted from reference scoring. [Mayère et al., 2022](https://doi.org/10.1126/sciadv.abm0972) · [GEO GSE184708](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184708)

### Reproduction

Prepare the public reference files with the fetch, selection and Matrix Market filtering commands in the [E01 protocol](../E01/README.md). Run `bash run.sh REF ../E02/e02.py WORK OUT` with Python, NumPy, pandas, SciPy and gzip. The script scores the E01 stratified selection plus otherwise missing stage-specific epithelial and mesonephric comparators. Each output group records its available and selected denominators. The combined supporting-like row overlaps the two native label rows. Use the cell counts to pool captures. Averaging their percentages weights preparations equally.
