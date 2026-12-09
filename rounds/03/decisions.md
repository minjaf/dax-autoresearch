# Round 3 decisions

**E07 · Can the new cell labels pass independent marker checks in every animal?** The genomics researcher proposed excluding globins and setting a per-mouse accuracy threshold. We reuse the two E01 predictions. For each mouse, require recovery of at least 80% of Sertoli and erythroid marker-positive controls separately, counting uncertain calls as misses. Report the number of control cells and any overlap between marker genes and classifier features. These controls are proxies for cell identity.

**E08 · Is lower Sertoli Nr0b1 robust to depth and maturation?** The physiology researcher proposed matching on those two variables and excluding hemoglobin-rich cells. With the original annotations, evaluate matched animal-level expression and common support. A sign change, limited shared support or sensitivity to removing hemoglobin-rich cells weakens claims of a persistent effect in comparable Sertoli cells.

The student’s rare-state model faces limited support in the original marker test and a poorly recovered public reference population. Both are recorded in [round 2](../02/results.md). This is the final experimental round.
