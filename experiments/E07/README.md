# E07 · Can globin-masked transfer recover independently marked Sertoli and erythroid cells?

Masking globin features increased Sertoli positive-control recovery in each of four mice. Recovery reached 55.7–65.6%, below the prespecified 80% in every mouse. Erythroid recovery reached 83.0–92.4% and passed in all four. The transfer therefore fails the requirement that **both control classes recover at least 80% in every mouse**.

| Mouse | Sertoli controls | Correct, original | Correct, globin-masked | Erythroid controls | Correct, original | Correct, globin-masked |
|---|---:|---:|---:|---:|---:|---:|
| A1 | 1,563 | 291 (18.6%) | 1,022 (65.4%) | 546 | 536 (98.2%) | 453 (83.0%) |
| A2 | 809 | 169 (20.9%) | 451 (55.7%) | 171 | 167 (97.7%) | 145 (84.8%) |
| A3 | 585 | 49 (8.4%) | 327 (55.9%) | 511 | 509 (99.6%) | 472 (92.4%) |
| A4 | 569 | 112 (19.7%) | 373 (65.6%) | 439 | 433 (98.6%) | 373 (85.0%) |

We used the same cells and controls for both saved fits. All 44,093 original observations had a unique identifier, one indexed call from each fit, and a mouse assignment. The test defined controls using expression alone, before examining recovery. None of the nine genes entered either final classifier feature set. A positive gene had expression strictly greater than zero in the staged log1p-normalized matrix.

- A Sertoli control required *Amh* and at least one of *Dmrt1*, *Cyp26b1*, or *Ptgds*.
- An erythroid control required *Klf1* or *Epb42* plus a distinct gene from *Epb42*, *Rhag*, *Ermap*, and *Spta1*. *Epb42* alone could not qualify a cell.
- Cells satisfying both gates were excluded from both denominators: 180, 33, 128 and 81 in A1–A4, respectively. The expected atlas labels were Sertoli and Blood. A wrong label or an uncertain call counted as a miss. All eight denominators exceeded the prespecified minimum of 20.

These tests measure recovery among marker-positive cells. The erythroid result applies to the erythroid subset of the atlas Blood class. The controls may preferentially select cells with higher expression or particular developmental states. Neither class provides a census of the tissue or a measurement of classifier precision. The improvement after masking supports sensitivity to globin features. The persistent Sertoli shortfall limits the use of transferred Sertoli labels for genotype inference.

## Reproduction

Run `python3 verify_recovery.py --data STAGED_DATA --unmasked-features ORIGINAL_FEATURES.tsv --masked-features MASKED_FEATURES.tsv --output RESULTS` with NumPy and SciPy. The program reads previously exported CSR expression, the shared ordered observations and gene names, both saved predictions, the anonymous mouse map and the two final selected-feature lists. It validates dimensions, uniqueness of the original observations and a one-to-one match of the 0-based prediction indices to the original observation order. The computation uses the existing transfers without refitting or threshold tuning. The accompanying TSVs contain aggregate recovery, excluded dual positives and feature-list membership. No per-cell records are included.
