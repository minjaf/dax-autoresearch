# Round 6 · What the rearrangements change

[Decisions](plan.md) · [Leading findings](../../FINDINGS.md) · [Validation plan](../../VALIDATION.md)

**All three reviewers favored a tissue-dependent regulatory effect in adult Dax-short mice.** They differed on whether the two neighboring genes respond in the same cells and on which mechanism to test first. The human deletion and embryonic Dax+Long deletion require separate tests.

## The adult result survived full sequencing

![Adult mouse Nr0b1 and Gk change in opposite directions in the epididymal head and testis. The adrenal estimates are less certain.](adult.svg)

[Aggregate inputs](adult.tsv) · [Figure code](plot.py) · [E21 methods and TPM estimates](../../experiments/E21)

All 46 cleaned FASTQ files passed vendor checksums. The 547,559,141 read pairs came from **eight males**, each with a testis and proximal epididymis library, plus seven adrenal libraries. Omitting the degraded adrenal leaves two control adrenals. The figure shows locus-specific fragments. Transcript abundance estimates use a different denominator.

For each male we subtracted testis from epididymis on the log₂(TPM + 1) scale. The carrier–control differences were **+4.44 for *Nr0b1*** and **−2.80 for *Gk***. Each had two equally or more extreme allocations among 70 possible mouse labelings. Coding-sequence and junction checks preserved separation in both reproductive tissues. All 76 unambiguous changes selected in the earlier analysis agreed in direction. These are technical checks on the same animals. All permutation results here are exploratory.

## Which explanations survived?

| Evidence | Decision |
| --- | --- |
| [E24 · RNA origin](../../experiments/E24) | In carrier caput, 211 fragments supported splicing and 29 were compatible with precursor RNA. All four carriers contributed intronic evidence. Only one contributed the four direct exon–intron links. Exclusively mature RNA is less persuasive. Shed nucleated cells or retained introns could still mimic local transcription. |
| [E26 · Anatomical mixture](../../experiments/E26) and [E15 · Luminal signaling](../../experiments/E15) | A seven-region mixture predicts essentially unchanged *Nr0b1* and *Gk*. Dilution alone would require replacing at least 72% of caput RNA to explain the *Gk* fall. The 328-gene luminal deprivation score was nearly flat. Healthy reference data can miss an abnormal population. |
| [E24 · Endocrine revision](../../experiments/E24/endocrine) | Full-depth *Hsd3b1* and *Sult1e1* fell by 0.48 and 0.70 log units relative to Leydig markers, reversing the earlier interpretation. The adrenal sterol score rose by 1.06 and remained elevated without the degraded control. In caput all 16 sterol genes decreased. The RNA panels did not reliably track progesterone within groups. |
| [E25 · Tissue controls](../../experiments/E25) and [E11 · Physiology](../../experiments/E11) | The motility deficit merits follow-up in the same animals used for molecular assays. The assays cannot currently be paired reliably. The 66 microscopy fields represent one male per genotype. Normal tubule stage can alter the image metric, but held-out stages explained less than the observed contrast. |
| [E22 · Embryo recount](../../experiments/E22) and [E10 · qPCR](../../experiments/E10) | Two *Gk* molecules occurred in retained deletion barcodes before processing, despite zero positive cells in the final object. Their origin is unresolved. The single-cell and qPCR data cannot establish that lower *Nr0b1* precedes a change in *Sox9*. |
| [E23 · Human co-accessibility](../../experiments/E23/REPORT.md), [E18 · Chromatin](../../experiments/E18/REPORT.md) and [E13 · Reporter](../../experiments/E13/REPORT.md) | In 24 reference gonad donors, lost 106679 and retained 106680 were more accessible than flanks in 23 donors each. Neither showed clear early XY coupling to *NR0B1*. The early 106680 signal favored *GK* and weakened with lineage restriction. The strongest reporter pair beat both flanks in zero donors. Normal accessibility cannot establish mutant contacts. |
| [E25 · Human adrenal](../../experiments/E25/adrenal) | Six further libraries supported cortical expression of *NR0B1* and *GK*. No consistent zonal preference emerged. Predicted contacts in four reference cortical populations provide little support for a dominant deleted *NR0B1* enhancer. |

## Three reviews of the same evidence

- [Regulatory genomics](reviews/genomics.md) lowered the priority of a single conserved enhancer. Compare restoration of boundary insulation with restoration of the lost element in the exact human rearrangement.
- [Reproductive physiology](reviews/physiology.md) prioritized separate restoration of GK activity and physiological NR0B1 expression. Measure glycerol use, supporting-cell fate and stimulated adrenal output in the corresponding lineages.
- [Student](reviews/student.md) proposed a two-population alternative. Displaced outlet cells might supply *Nr0b1* while resident cells independently reduce *Gk*. Map both transcripts across the intact tract.

**First decision.** Validate inherited junctions and locate nascent *Nr0b1* in matched washed epithelium and luminal material alongside intact sections. If resident cells account for the signal, measure promoter contacts in those cells. If it follows displaced cells, quantify their origin and transit. The [validation plan](../../VALIDATION.md) sets out the parallel human comparisons and physiological endpoints.

The three final reviews complete the six-round program. Informative biological tests remain.
