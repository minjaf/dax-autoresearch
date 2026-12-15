# Findings at the end of round 3

**Later clarification.** [Reconstructing the original counts](../../experiments/E22) found two *Gk* molecules in the retained deletion barcodes. The zero described below applies only to the processed object.

1. **The embryonic deletion has a clear Gk RNA signature.** The retained matrix had 0/16,786 and 0/9,088 Gk-positive deletion cells versus 129/12,628 and 57/5,591 control cells. Two groups in older pseudobulk exports contain trace mutant signal of unresolved origin. Enzyme activity and the human metabolic mechanism remain unmeasured here. [Direct measurement](../../experiments/E04)

2. **Whole gonads show lower mean Nr0b1 and higher Sox9 in each deletion mouse than in either control.** Broad cell proportions explained 20% or 45% of the average Sox9 shift under the two original annotation schemes. A difference within labels persisted after removing the deepest control. Finer cell states and technical differences remain plausible. [Decomposition](../../experiments/E05)

3. **A persistent Sertoli-specific change is unresolved.** Masking globin genes moved the external classifier from 758 to 8,678 Sertoli calls. Fewer assigned cells expressed Nr0b1 in each deletion mouse, but mean expression changed direction across animal pairs. The masked classifier recovered only 56–66% of held-out Sertoli marker controls. One control had no eligible Sertoli cells at the primary 5% globin cutoff. In a subsequent sensitivity check, relaxation to 10%, 15% or 20% gave lower matched mean Nr0b1 in all four deletion–control pairs under the manual Sertoli label and in three of four under the custom label. The early Sertoli result varied with the cutoff. [Cutoff analysis and figure](../../experiments/E08/globin-sensitivity.md) [Reannotation](../../experiments/E01/summary.md) · [Final validation](results.md)

4. **The RNA measurements give little leverage on rete expansion.** Thirteen project cells met the broad marker rule, none the strict rule. In an external atlas, 178/311 supporting-like cells expressed Pax8, but the same strict rule recovered zero. Rete expansion is neither demonstrated nor excluded. [Project test](../../experiments/E02) · [Public calibration](../../experiments/E06)

Wild-type Sertoli chromatin was accessible at the Nr0b1 promoter. The published contact lists did not resolve its regulatory partners. The embryonic deletion and adult inversion cohorts answer different questions. [Chromatin audit](../../experiments/E03) · [Evidence and sample key](../../data/evidence.md)
