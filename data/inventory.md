# Embryonic single-cell expression inventory

The DAX+Long merged object contains 44,093 retained cells from four male mice and 20,860 gene features. The biological replicates are the four mice. Two mice carry the long deletion (1A5 and 2C3) and two are controls (1B4 and 2B6). The normalization and QC checks below are descriptive and any downstream comparisons are exploratory.

## Expression and annotations

| Object | Representation | Usable interpretation |
| --- | --- | --- |
| `X` | Dense float32, 44,093 × 20,860 | Includes negative, fractional values. Use only for analyses designed for scaled expression. |
| `raw/X` | CSR float32, 44,093 × 20,860, 56,562,952 stored values | Natural log of one plus expression normalized to 10,000 per cell. An empty sparse coordinate denotes zero. |
| `layers` | Empty | No separately stored integer UMI matrix. |
| `obs` | Animal ID, total counts, detected genes, mitochondrial counts and percentage, doublet score and call, Leiden, over-clustering, manual/default/custom annotations and confidence fields | Animal IDs join the four expression columns to study design. The observation table has no explicit genotype or library-pool column. Genotype was obtained from the project sample records. |
| `var` and `raw/var` | 20,860 unique feature names in each index | The two feature-name vectors match in full, including order. All 44,093 observation identifiers are unique. |
| `obsm` and `obsp` | PCA, UMAP, graph connectivity and distances | Precomputed project embeddings and neighbor graph. |

The gene-by-mouse export contains 10,084 retained genes and one normalized expression profile for each of the four animals. Column sums range from 988,925 to 993,941 over the exported genes. It can be read without the H5AD. It is derived from the embryonic single-cell libraries. Its filename is `pdata_by_mouse_expression_matrix.csv` and its SHA-256 is `831f9e2b0b9d2e4554388a8f373053ddfce09d39cfca63cc26843d0d114ff87d`.

## Retained cells by animal

| Mouse | Genotype | Cells | Median counts in `obs` | Median genes | Median MT % | Cells with MT > 10% | Doublet score, 95th percentile |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1A5 | Long deletion | 16,786 | 1,667.5 | 818 | 1.428 | 0 | 0.15945 |
| 1B4 | Control | 12,628 | 1,683 | 792 | 1.469 | 0 | 0.15734 |
| 2B6 | Control | 5,591 | 5,987 | 1,118 | 0.496 | 0 | 0.12938 |
| 2C3 | Long deletion | 9,088 | 1,770 | 808 | 1.023 | 0 | 0.16645 |

Every retained cell has `predicted_doublet=False`. Filtering on this flag or on mitochondrial percentage greater than 10 removes zero cells from this release. Mouse 2B6 has fewer retained cells and higher median depth than the other mice.

## Normalization audit

Across all 44,093 cells, `sum(expm1(raw.X))` ranged from 9,999.99713 to 10,000.00312. This identifies the natural-log transform and a normalization target of 10,000. Multiplying the linearized values by the recorded `obs.total_counts / 10000` gave integer residuals below 0.001 for 97.033% of 56,562,952 stored values. The maximum residual was 0.49998. In 35,771 of 44,093 cells, the rounded values summed to the recorded QC depth.

An alternative reconstruction infers the retained-feature depth of each cell from its smallest positive value. If at least one gene has a single retained molecule, the depth is `R = round(10000 / min(expm1(nonzero raw.X)))`. Rounding `expm1(raw.X) × R / 10000` gave row sums equal to `R` in **all 44,093 cells**. Of all nonzero entries 99.9902% were within 0.001 of the nearest integer, and the maximum absolute residual was 0.01313. The inferred depth equalled the recorded QC depth in 35,677 cells and was lower by 1–22 molecules in 8,416 cells. Raw barcoded reads or the primary counting output would be needed to verify the original molecule assignments. Label these quantities **inferred retained-feature counts** wherever used.

| Animal | Cells with inferred depth equal to recorded depth | Range of inferred minus recorded depth | Largest residual using recorded depth | Largest residual using inferred depth |
| --- | ---: | ---: | ---: | ---: |
| 1A5 | 14,530 / 16,786 | −9 to 0 | 0.49903 | 0.00876 |
| 1B4 | 10,459 / 12,628 | −16 to 0 | 0.49982 | 0.00604 |
| 2B6 | 3,650 / 5,591 | −20 to 0 | 0.49991 | 0.00558 |
| 2C3 | 7,038 / 9,088 | −22 to 0 | 0.49998 | 0.01313 |

The count-depth audit can be repeated with `python audit_h5ad.py INPUT.h5ad --out summary.json`. It reads the CSR arrays and observation metadata and reports aggregate QC and reconstruction residuals by animal. Adding `--read-all` also computes SHA-256 and reads every HDF5 dataset. The audit uses h5py 3.16.0 and NumPy 2.5.5.

## Provenance

The complete source file, `DAX_merged_annotated_3.h5ad`, is 4,167,278,037 bytes. Its computed SHA-256 is `694fac8c8a4c8cb87c031b5c2f061360efcad95e497bd677979e331eaaccad42`. On 9 December 2026 a full HDF5 read-through traversed all 59 datasets (1,040,381,171 logical elements), validated the CSR indices, and found finite values throughout both expression matrices. On 10 December 2026, a separate full-file SHA-256 pass reproduced the recorded digest. The source reported a modification time of 15 April 2026 12:24 UTC and a stable ETag during download. The source listing supplied no publisher checksum for an independent digest comparison.
