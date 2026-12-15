# E22 · What remains of Gk, and which expression changes survive processing?

**There is a very small *Gk* trace in the original deletion libraries.** Four molecules in all raw barcodes contrast with 529 in controls. Three occur in vendor-called cells, and two occur in cells kept by the project. The [processed matrix](../E04/README.md) reports no positive deletion cells. Cell removal alone therefore cannot explain the processed zeros. The step that changed the two retained values remains unidentified.

## Independent alignment check

| Selection | Deletion | Control | Measurement |
|---|---:|---:|---|
| All raw barcodes | 4 | 529 | *Gk* UMIs |
| Vendor-called cells | 3 | 308 | *Gk* UMIs |
| Same barcodes as the final object | 2 | 195 | *Gk* UMIs in original counts |
| Same barcodes as the final object | 2 | 186 | Positive cells in original counts |
| Processed object | 0 | 186 | Positive cells in processed values |

We counted all primary alignments overlapping *Gk* and assigned to it. Among 44 deletion reads, 37 were multiply mapped. Seven had one reported mapping and passed the mapping filter. These collapsed to four distinct barcode–UMI pairs. The three in called cells identify exactly the three *Gk*-positive cells in the filtered count matrix. None of the four pairs also occurred in control *Gk* reads. All seven alignment starts fall inside both proposed [long-deletion intervals](../E14/atac.py). Confirm the inherited junction in each embryo before concluding that those starts are incompatible with the animal's genome.

No splice junction was seen among four deletion molecules, versus 41 of 529 control molecules. With only four molecules, a lack of splicing evidence is unsurprising. The trace does not establish functional *Gk* transcription, residual enzyme activity, or a source of contamination. The *Tasl* feature (5430427O19Rik) was absent from both deletion feature lists. Independent alignment counting found zero assigned molecules there versus 47 in controls.

## State and selection sensitivity

The same four embryos contributed throughout. Each entry gives deletion / control means of counts per million UMIs, with equal weight per embryo. Strata refer to the same labels or detection rules on both genotypes.

| Population | Minimum cells per embryo | *Nr0b1* | *Sox9* |
|---|---:|---:|---:|
| All vendor-called cells | 5,965 | 1.39 / 1.69 | 31.62 / 19.14 |
| Cells retained by project | 5,591 | 1.38 / 1.66 | 31.52 / 18.27 |
| Manual Sertoli | 56 | 4.13 / 11.55 | 311.98 / 244.74 |
| Manual early Sertoli | 653 | 7.37 / 7.06 | 210.03 / 193.19 |
| Supporting marker gate | 145 | 5.90 / 5.27 | 215.86 / 148.59 |
| Supporting gate with detected *Amh* | 126 | 6.02 / 6.45 | 221.46 / 163.73 |
| Interstitial marker gate | 334 | 1.63 / 1.38 | 35.88 / 27.94 |
| Manual Leydig | 72 | 8.39 / 8.11 | 26.34 / 6.71 |

- **Lower *Nr0b1* depends on the cell definition.** Both deletion embryos fall below both controls in manual Sertoli cells. In early Sertoli, the independent supporting gate and interstitial gate, just two of four comparisons fall below controls. The marker gate contains only 11 versus eight *Nr0b1* UMIs. Its *Amh*-undetected subset has one versus zero, too sparse to assess maturation. The gates approximate states and cannot prove age matching.
- **Higher *Sox9* persists more widely.** All four comparisons favor higher expression in manual Sertoli and the marker gate. Three favor higher expression before project cell selection and four afterward. The mean direction survives. Formal genotype inference is limited by two animals per group.
- **The background also differs.** Uncalled barcodes containing 1–10 UMIs have *Sox9* at 24.12 / 14.61 and *Nr0b1* at 1.30 / 1.60 CPM. This background proxy can contain shed RNA or small cells. It makes low expression outside supporting cells difficult to localize. *Tab3* in manual Sertoli cells is higher in all four comparisons (10.61 / 4.09 CPM) but derives from only 31 / 11 molecules. Independent spatial evidence is needed.

[Group expression and detection](expression.tsv) · [Alignment counts](mapping.tsv) · [Methods and reproduction](methods.md)
