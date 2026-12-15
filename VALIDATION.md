# Which experiment would decide the mechanism?

The key distinction is between **loss of a regulatory sequence**, **misuse of a retained element after the neighborhood changes**, and **a change in the abundance or state of the cells being measured**. These predictions guide prospective validation. None of the proposed measurements is reported here as completed.

## 1 · Establish the allele and find the cells that make the RNA

**Start here.** Confirm that the sampled animals carry the reconstructed junctions and copy numbers. Phase each inherited allele, particularly the long line, because the founder carries more than one junction. Resolve the human sequence with the revised join and distinguish partial gene loss from a change of position. Verify the sex, stage, litter and assay identities against the sample register before combining measurements.

In the short line, compare testis, rete, efferent ducts, initial segment, proximal and distal epididymis from the same males. Retain paired luminal material and washed epithelium. Use multiplex RNA localization for *Nr0b1* exons, precursor RNA and *Gk*, with morphology and at least two cell-identity markers per compartment. Include littermate controls, blinded counting, probe specificity controls and a verified endogenous positive. The original antibody panels do not support quantitative NR0B1 localization.

| Observation | Interpretation and decision |
| --- | --- |
| Nuclear precursor foci and mature RNA in the same resident cell class, with reciprocal *Gk* changes | Advance a local regulatory hypothesis. Test promoter interactions in that cell class. |
| Signal follows luminal material and disappears after washing, despite positive tissue probes | Prioritize transport, sperm retention or shedding. |
| Expression per cell is stable, while the abundance or position of a cell population changes | Quantify anatomical redistribution. Include the rete and efferent ductules in subsequent sampling. |

[Why bulk RNA is insufficient](experiments/E24) · [Anatomical controls](experiments/E26)

## 2 · Distinguish human sequence loss from rewiring

Use matched human supporting-cell and adrenal cortical differentiation models with hepatic cells for glycerol handling. Compare the exact rearrangement, an isogenic correction, an isolated *GK* defect, and control cells from the same background. Include independent clones across differentiation batches and an additional background where available. Verify differentiation state independently of *NR0B1*. Compare nascent transcription, protein abundance and copy-number-aware promoter contacts **in the same lineage and developmental window**.

Use the [cross-species interval map](experiments/E18/REPORT.md) and [human co-accessibility checks](experiments/E23/REPORT.md) to prioritize the following comparisons.

| Comparison | Prediction to challenge |
| --- | --- |
| Lost 106679 ortholog with surrounding architecture preserved | If isolated loss reproduces the early expression and differentiation phenotype and correction restores it, loss of local regulatory input gains support. |
| Retained 106680 near the junction, compared with retained 106682 | Altered contacts involving a retained interval plus altered nascent transcription only on the full rearrangement favor rewiring. Measure *GK*, *TASL* and *TAB3* as alternative partners wherever their promoters remain. A contact change without altered transcription is insufficient. |
| Mouse 106675 versus its human ortholog | If supporting-cell activity is restricted to the mouse, remove this interval from the leading conserved explanation. A strong promoter signal in liver does not transfer to early gonad. |
| Exact rearrangement with selective restoration of GK function | Recovery of glycerol utilization alone separates a metabolic component. Recovery of supporting-cell and adrenal differentiation would instead implicate shared metabolic dependence. |

**Test architecture and dosage separately.** In the rearranged background, compare recovery of insulation with restoration of the missing candidate element, controlling for altered spacing and orientation. If insulation alone restores promoter contacts and transcription, favor a boundary effect. If the candidate alone rescues both while insulation stays altered, favor loss of enhancer input. Separately test whether restoring the normal time course of NR0B1 expression restores lineage function while glycerol utilization remains impaired.

**Direction matters.** Measure before, during and after commitment, avoiding pooling by nominal age alone. An early increase of *NR0B1* that precedes reduced SOX9/AMH induction supports excess or mistimed expression. A reduction preceding impaired supporting-cell specification supports insufficient dosage. Normal per-cell levels with altered cell proportions favor a state or survival defect. Track SOX9, AMH, FOXL2, supporting-cell abundance and cord organization. In mice, match by independent developmental landmarks and analyze each line separately. In the human adrenal model, distinguish cortical cell yield and definitive-zone-like differentiation from cortisol response per differentiated cell.

Relevant precedents include [other human Xp21 rearrangements](https://pubmed.ncbi.nlm.nih.gov/36227713/), [a mouse loss-of-function model](https://pubmed.ncbi.nlm.nih.gov/15944188/) and [human adrenal differentiation](https://pubmed.ncbi.nlm.nih.gov/41795428/). These models cannot determine the sign in the present rearrangement.

## 3 · Connect transcription to physiological function

**Adrenal and metabolic endpoints.** Measure adrenal cortical composition, sterol pools, steroid precursors, basal ACTH and stimulated corticosterone in mice of matched ages and collection times. Use cortisol in the human cortical model. Low stimulated output despite increased sterol synthesis would support compensated or impaired reserve. Normal responses would favor altered cholesterol handling with preserved reserve. Compare GK activity, free glycerol, urinary glycerol and glycerol-blanked triglycerides separately. Reduced glycerol utilization with a corrected triglyceride measurement supports a GK-specific biochemical mechanism. Persistently abnormal corrected lipids require a separate explanation. [Human glycerol metabolism](https://pubmed.ncbi.nlm.nih.gov/39512433/) · [Full-depth sterol analysis](experiments/E24/endocrine)

**Testicular steroid handling.** Compare Leydig cell density with *Hsd3b1* and *Sult1e1* expression per cell, local steroids and conjugates in the same mice. A persistent difference per cell at similar Leydig density favors altered steroid metabolism. A difference explained by cell counts would redirect attention to development or survival.

**Fertility.** Record viable single-sperm progressive motion in the same animals across segments, with blinded scoring of aggregation, morphology and mitochondrial sheath structure. Match handling time and temperature. Compare stage-matched tubules, rete and duct patency, and document total matings, plugs and pregnancies. Distinguish an early flagellar or viability defect from a failure to acquire progressive motility during transit. Measure epididymal OVCH2 and sperm ADAM3 processing alongside testicular and distal SLC9C1. Broad luminal deprivation has weak transcript support, but focal or protein-level impairment remains open. ADAM3 is a mouse endpoint. [Mouse luminal signaling](https://doi.org/10.1038/s41467-023-37984-x) · [Motility evidence](experiments/E11) · [Image calibration](experiments/E25/histology)

## Design safeguards

Use the animal as the unit for genotype, with paired tissues or repeated challenges nested within it. Block by litter and session, balance ages across groups, randomize processing, blind scoring and prespecify exclusions. Record cell fractions and within-state measurements separately. For cell models, technical wells sit within clones and differentiation batches. Define one primary endpoint per experiment and correct the remaining family of tests.

For scale, an independent two-arm comparison with a single two-sided α of .05 and 80% power requires **17, 26 or 45 evaluable animals per arm** for standardized differences of 1.0, 0.8 or 0.6. These are illustrations under equal variance. They are not sample sizes inferred from the small pilot. Estimate variance and within-litter correlations in a blinded pilot and use the intended paired or multilevel design for final planning. [Reproducible calculation](rounds/06/power.py)
