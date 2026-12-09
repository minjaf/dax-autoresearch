# Embryonic single-cell expression inventory

The DAX+Long merged object contains 44,093 retained cells from four male mice and 20,860 gene features. The biological replicates are the four mice. Two mice carry the long deletion (1A5 and 2C3) and two are controls (1B4 and 2B6). The normalization and QC checks below are descriptive and any downstream comparisons are exploratory.

## Expression and annotations

| Object | Representation | Usable interpretation |
| --- | --- | --- |
| `X` | Dense float32, 44,093 × 20,860 | Includes negative, fractional values. Use only for analyses designed for scaled expression. |
| `raw/X` | CSR float32, 44,093 × 20,860, 56,562,952 stored values | Natural log of one plus expression normalized to 10,000 per cell. An empty sparse coordinate denotes zero. |
| `layers` | Empty | No separately stored integer UMI matrix. |
| `obs` | Animal ID, total counts, detected genes, mitochondrial counts and percentage, doublet score and call, Leiden, over-clustering, manual/default/custom annotations and confidence fields | Animal IDs join the four expression columns to study design. Genotype was obtained from the project sample records. |
| `var` and `raw/var` | Feature names in the index | Match features with the index of the expression slot used. |
| `obsm` and `obsp` | PCA, UMAP, graph connectivity and distances | Precomputed project embeddings and neighbor graph. |

The gene-by-mouse export contains 10,084 retained genes and one normalized expression profile for each of the four animals. Column sums range from 988,925 to 993,941 over the exported genes. It can be read without the H5AD. It is derived from the embryonic single-cell libraries. Its filename is `pdata_by_mouse_expression_matrix.csv` and its SHA-256 is `31f9e2b0b9d2e4554388a8f373053ddfce09d39cfca63cc26843d0d114ff87d`.

## Retained cells by animal

| Mouse | Genotype | Cells | Median counts in `obs` | Median genes | Median MT % | Cells with MT > 10% | Doublet score, 95th percentile |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1A5 | Long deletion | 16,786 | 1,667.5 | 818 | 1.428 | 0 | 0.15945 |
| 1B4 | Control | 12,628 | 1,683 | 792 | 1.469 | 0 | 0.15734 |
| 2B6 | Control | 5,591 | 5,987 | 1,118 | 0.496 | 0 | 0.12938 |
| 2C3 | Long deletion | 9,088 | 1,770 | 808 | 1.023 | 0 | 0.16645 |

Every retained cell has `predicted_doublet=False`. Filtering on this flag or on mitochondrial percentage greater than 10 removes zero cells from this release. Mouse 2B6 has fewer retained cells and higher median depth than the other mice.

## Normalization audit

A seeded sample of six cells per mouse contained 29,259 nonzero entries. Across the 24 cells, `sum(expm1(raw.X))` ranged from 9,999.99862 to 10,000.00088. Multiplying those linear values by `obs.total_counts / 10000` gave a median absolute distance to an integer of 0.000000094, a 99th percentile of 0.00101 and a maximum of 0.373. Rounded row sums matched the stored totals in 21 of 24 cells. The other three sums fell short by up to two. A reconstruction that uses the smallest positive expression to infer a retained library depth requires the assumption that each cell has at least one gene represented by one molecule.

The count-depth audit can be repeated with `python audit_h5ad.py INPUT.h5ad --out summary.json`. It reads the CSR arrays and observation metadata and reports aggregate QC and reconstruction residuals by animal.

## Provenance

The H5AD HTTP source reported 4,167,278,037 bytes, modification date 15 April 2026 12:24 UTC, and a stable ETag during range downloads. A publisher checksum was unavailable in the source listing. A computed SHA-256 and a read-through integrity check will be recorded when the full transfer completes. The original filename is `DAX_merged_annotated_3.h5ad`.
