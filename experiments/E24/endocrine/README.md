# Full-depth check of E20 · A revised testicular result

**The selective testicular decrease in *Hsd3b1* and *Sult1e1* survives comparison with Leydig markers at full depth.** [E20](../../E20/README.md) found the two genes changed approximately in proportion to the reference markers at two million pairs. That conclusion was sensitive to the low-abundance *Lhcgr* estimate. These are the same 23 libraries, with more reads.

## Testis

| Carrier minus control mean log₂(TPM + 1) | Initial 2M | Full |
|---|---:|---:|
| *Insl3* | −0.02 | −0.06 |
| *Lhcgr* | −1.17 | −0.26 |
| *Hsd3b1* | −0.60 | −0.64 |
| *Sult1e1* | −0.67 | −0.87 |
| *Hsd3b1* minus mean of *Insl3*, *Lhcgr* | −0.005 | −0.48 |
| *Sult1e1* minus mean of *Insl3*, *Lhcgr* | −0.07 | −0.70 |

[Individual gene estimates](anchors.tsv) show that each affected gene declines more than either reference. At full depth, residual contrasts remain negative under all single-mouse omissions. The ranges are −0.61 to −0.40 and −0.81 to −0.59 respectively. The [count-based sensitivity check](contrasts.tsv) using median-ratio normalized estimated counts gives −0.46 and −0.74. The two-sided permutation p values on the TPM scale are .057 and .029 before multiplicity adjustment. Proportional reduction in the Leydig population alone is a weaker explanation. Marker expression itself can change with cell state, so counts and within-cell expression still need verification.

The *Cyp17a1*, *Hsd17b3* panel changed by −0.09 (p = .63). The pattern could reflect altered steroid synthesis and estrogen handling in a subset of cells. It cannot establish a global androgen deficit or explain sperm dysfunction. Compare Leydig cell density, expression per cell, and intratesticular steroids and conjugates in matched animals.

## Sterol synthesis and progesterone

- Adrenal sterol synthesis rose by **1.06** across 16 genes, with 14 increasing. Single-mouse omission gave +0.82 to +1.21. The difference remained +1.20 without the degraded control, +0.99 on the second collection day and +1.17 using normalized counts. No [abundance-matched set](matched.tsv) out of 5,000 reached this magnitude. This is a scale check on a selected pathway.
- In caput all 16 genes decreased, mean −0.23, p = .057. Testis shifted by −0.05, p = .57. Within mice, the adrenal-minus-caput and adrenal-minus-testis genotype contrasts were +1.27 and +1.12, each p = .057.
- Sterol supply relative to cortical identity remained elevated (+0.78). Entry (+0.22) and conversion (+0.11) had leave-one ranges crossing zero. The cortical maintenance panel was near neutral (+0.07). [The independent chronic ACTH comparator](acth.tsv) still differs in the directions of lipogenesis, ACTH reception and the sterol-minus-cortex score.
- With normalized specimen labels, the [E11 comparison](p4_rna.txt) gives a minimum within-genotype p of .816 across the five original RNA panels. The proposed link to circulating progesterone remains unresolved. The single time point, limited cohort and lack of an independently verified specimen register restrict interpretation.

## Reproducing the analysis

Rerun [panels.py](../../E20/panels.py) and [acth.py](../../E20/acth.py) on the full E09 directory, then [p4_rna.py](../../E11/p4_rna.py) on the original assay reports and full gene TPM table. The links above show selected group contrasts. Run [anchors.py](anchors.py) with the parent folder containing both E09 runs. [E20](../../E20/README.md) documents the independent study, gene sets and caveats. All p values here are exploratory.
