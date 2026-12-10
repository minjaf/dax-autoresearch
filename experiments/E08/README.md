# E08. Can Sertoli cells be matched for maturation, depth and globin expression?

The four embryos provided **no common strata** for the prespecified comparison. After limiting globin expression to 5% of the per-cell total, the deepest control contributed zero cells under each original Sertoli label. Matched *Nr0b1* abundance and detection are therefore undefined for every deletion–control comparison. This experiment cannot determine whether *Nr0b1* differs within comparable Sertoli cells.

| Original label | Cells before globin filtering | Cells passing in the deep control | Passing cells in each other animal, range | Joint strata meeting support |
|---|---:|---:|---:|---:|
| Manual Sertoli | 535 | 0/56 | 52–183 | 0/4 |
| Custom Sertoli | 2,246 | 0/384 | 97–427 | 0/4 |
| Manual early Sertoli | 6,035 | 0/653 | 46–277 | 0/4 |

### Sensitivity analyses

Matching depth and maturation without the globin exclusion retained all four strata and all eligible cells in each label. Compared with either control, both deletion mice had lower mean matched *Nr0b1* using manual Sertoli labels (4/4 comparisons; deletion minus control −0.0710 to −0.00490). The custom label gave 3/4 lower (−0.0733 to +0.0247), and manual early Sertoli gave 2/4 lower. These estimates address cells across the full globin distribution.

When the deep control was omitted, the low-globin sample included only one control. Both deletion mice had lower values with manual Sertoli labels (−0.0580 to −0.00890; all eligible cells covered). Both had higher values with custom Sertoli labels (+0.00131 to +0.0496; 93–96% covered). The sensitivity to annotation and the single remaining control limit physiological interpretation.

### Matching rule

The maturation score was the mean log-normalized expression of *Amh*, *Dhh*, *Dmrt1* and *Cldn11*. The targets *Nr0b1* and *Sox9* did not enter the score. For each original label, animal-equal-weight medians split both score and recorded sequencing depth into low and high groups. The cut points were fixed before globin exclusion. A shared stratum required five cells from each of the four mice under both conditions. The interpretation rule required at least two shared strata, 20 retained cells and 50% eligible-cell coverage in every mouse after filtering. No cell from any animal qualified for this four-animal support set.

For each cell, the globin fraction divides the sum of linearized expression of eight globin genes (*Hba-a1*, *Hba-a2*, *Hba-x*, *Hbb-bh1*, *Hbb-bh2*, *Hbb-bs*, *Hbb-bt*, *Hbb-y*) by the sum of linearized expression across all 20,860 native features. Each value is transformed with `expm1` before summation. The directly measured all-feature totals across 44,093 cells ranged from 9,999.99713 to 10,000.00312. The outcome is mean linearized *Nr0b1* normalized per 10,000, with detection defined as a positive value.

The analysis treats each mouse as a biological replicate. It preserves missing comparisons and records eligible cells, support, coverage and both outcome readouts. Run `python match.py STAGED_DATA OUTPUT_DIRECTORY`. [Analysis code](match.py)

[Post hoc sensitivity across six globin settings](globin-sensitivity.md)
