# E08 sensitivity to the globin cutoff

The original 5% globin cutoff left no sufficiently supported maturation-and-depth stratum in all four mice. We kept the E08 matching design fixed and evaluated four additional cutoffs and an unfiltered comparison. At 7.5%, every mouse contributed cells, but all three label sets still failed at least one support requirement. At 10%, 15%, 20% and without exclusion, all four strata were supported for each original label.

Under the manual Sertoli label, mean matched *Nr0b1* was lower in both deletion animals than in either control at every supported cutoff. The custom Sertoli label gave a lower value in three of the four pairs throughout. Manual early Sertoli cells gave four lower pairs at 10% and two lower pairs at the other supported cutoffs. The 5% primary comparison remains undefined. The change under the early label and the difference between label sets limit evidence for a persistent Sertoli-cell effect.

![Ranges of four mouse-pair differences across the globin cutoffs for each Sertoli annotation](globin-sensitivity.svg)

| Original label | Maximum globin | Shared strata / 4 | Minimum cells retained | Minimum coverage | Meets rule | Lower pairs / 4 | Deletion − control, CP10k range |
| --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| Manual Sertoli | 5% | 0 | 0 | undefined | No | — | — |
| | 7.5% | 2 | 14 | 59.0% | No | — | — |
| | 10% | 4 | 51 | 100% | Yes | 4 | −0.07097 to −0.00653 |
| | 15% | 4 | 56 | 100% | Yes | 4 | −0.07097 to −0.00555 |
| | 20% | 4 | 56 | 100% | Yes | 4 | −0.07097 to −0.00555 |
| | No cutoff | 4 | 56 | 100% | Yes | 4 | −0.07097 to −0.00490 |
| Custom Sertoli | 5% | 0 | 0 | undefined | No | — | — |
| | 7.5% | 1 | 19 | 31.6% | No | — | — |
| | 10% | 4 | 232 | 100% | Yes | 3 | −0.06357 to +0.02370 |
| | 15% | 4 | 377 | 100% | Yes | 3 | −0.07363 to +0.02511 |
| | 20% | 4 | 378 | 100% | Yes | 3 | −0.07354 to +0.02478 |
| | No cutoff | 4 | 384 | 100% | Yes | 3 | −0.07330 to +0.02469 |
| Manual early Sertoli | 5% | 0 | 0 | undefined | No | — | — |
| | 7.5% | 0 | 0 | 0% | No | — | — |
| | 10% | 4 | 204 | 100% | Yes | 4 | −0.04365 to −0.01306 |
| | 15% | 4 | 613 | 100% | Yes | 2 | −0.03173 to +0.02129 |
| | 20% | 4 | 642 | 100% | Yes | 2 | −0.03059 to +0.02172 |
| | No cutoff | 4 | 653 | 100% | Yes | 2 | −0.02878 to +0.02160 |

For each label set, four strata were defined once using the animal-equal-weighted medians of depth and the four-gene maturation score in unfiltered cells. Each shared stratum required at least five cells per mouse both before and after the indicated cutoff. Eligibility required at least two shared strata, at least 20 cells retained in them per mouse, and at least 50% coverage in each mouse. Coverage is retained cells divided by all cells of that label passing that cutoff in that mouse. It is undefined for a mouse with zero passing cells. Thus 100% coverage means all cells **passing the cutoff** were covered by the shared strata.

The standardized mean for each mouse sums its within-stratum mean linearized *Nr0b1* expression, including zeros, weighted by the average of the four mice's unfiltered stratum proportions renormalized over the shared strata. Each reported range covers the four deletion–control animal pairs, which reuse the same two mice per genotype. All 12 accepted combinations used the same four strata within each label. The cutoff grid was fixed before its effect estimates were computed.

Run `python globin_sensitivity.py STAGED_DATA OUTPUT_DIRECTORY` alongside `match.py`. The output directory receives summary and per-animal diagnostics. [Sensitivity script](globin_sensitivity.py) · [Original matching rules](README.md)

[Aggregate data for the figure](globin-sensitivity.tsv) · [Plotting code](plot_sensitivity.py)
