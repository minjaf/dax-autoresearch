# E05. Do captured cell proportions account for gonadal Nr0b1 and Sox9 differences?

Whole-gonad mean *Nr0b1* was lower and *Sox9* higher in both deletion embryos than in either control. Changes in the proportions of the original manual or custom cell labels accounted for part of the *Sox9* difference. For both genes, a difference within the existing labels remained in every animal pair.

### Mean difference across four deletion–control comparisons

Each embryo contributes equally. Values are differences in per-cell normalized expression per 10,000, averaged over all recovered cells of each animal, including zeros. The terms in each row sum to the observed difference before rounding.

| Gene | Cell labels | Observed difference | Cell proportions | Within-label expression | Labels present on only one side |
|---|---|---:|---:|---:|---:|
| Nr0b1 | Manual | −0.00808 | +0.00062 | −0.00870 | 0 |
| Nr0b1 | Custom | −0.00808 | +0.00295 | −0.01103 | 0 |
| Nr0b1 | Atlas transfer, exploratory | −0.00808 | +0.00038 | −0.00846 | 0 |
| Sox9 | Manual | +0.21309 | +0.09528 | +0.11780 | 0 |
| Sox9 | Custom | +0.21309 | +0.04167 | +0.17142 | 0 |
| Sox9 | Atlas transfer, exploratory | +0.21309 | +0.02385 | +0.18901 | +0.00023 |

The original labels assigned 45% (manual) or 20% (custom) of the average *Sox9* difference to cell proportions. For *Nr0b1*, the average proportion term opposed the observed decrease. Omitting the deepest control, 2B6, left within-label terms of −0.00778 and −0.00843 for *Nr0b1*, and +0.15624 and +0.18582 for *Sox9* (manual and custom). Every individual animal pair retained the same sign for the within-label term under both schemes. The four comparisons share animals and supply two biological observations per genotype.

The first atlas transfer frequently assigned original Sertoli cells to Blood. The Blood label contributed +0.17868 of the +0.18901 atlas within-label *Sox9* term and −0.00599 of the −0.00846 *Nr0b1* term. This transfer failure prevents cellular attribution from the atlas decomposition. Even with the original labels, differences within a label can reflect unresolved cell states, sampling, sequencing depth or expression within comparable cells. Spatial measurements within anatomically identified cells would distinguish these possibilities.

### Calculation

For each animal, its mean is the sum of each label’s cell fraction (`p`) times its mean `expm1(raw/X)` (`m`). For labels present in both animals, the symmetric proportion component is `(p_del − p_WT) × (m_del + m_WT)/2`. The within-label component is `(p_del + p_WT) × (m_del − m_WT)/2`. Each label seen in only one animal contributes its observed signed `p × m` separately. Its unobserved mean stays undefined. All native manual and custom labels were shared. Two to six atlas labels per pair occurred only on the deletion side. Uncertain cells stayed in the denominator.

The calculation used 44,093 cells and checked the atlas row index against every native expression row. The maximum absolute closure residual across the 24 gene–pair–annotation combinations was below 10⁻¹⁵. Run `python decompose.py STAGED_DATA OUTPUT --atlas E01-cell-calls.tsv.gz` to generate per-label, per-pair and leave-one-animal-out tables. [Analysis code](decompose.py)
