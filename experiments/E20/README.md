# E20 · Adrenal sterol supply, steroid conversion and the glycerol alternative

> **Updated at full depth.** [The complete analysis](../E24/endocrine) finds 14 of 16 adrenal sterol genes increased. In testis, *Hsd3b1* and *Sult1e1* now fall more than either Leydig marker. The earlier conclusions below reflect limited read depth.

**Dax-short strongly elevates the adrenal sterol synthesis RNA program.** The same males have smaller changes in the opposite direction in testis and caput. The endocrine consequences remain uncertain. Tissue composition, steroid turnover and increased demand can all separate supply-gene expression from circulating progesterone.

## Is the shift specific?

We analyzed [E09](../E09/README.md) at two million paired fragments per library. Each mouse contributes one score per tissue, averaged across genes on the log₂(TPM + 1) scale. Entries are carrier minus control means. P values are unadjusted exact label permutations of the absolute difference. Panels are exploratory and overlap. They were selected after the original project findings were known.

| Adrenal panel | All, 4 vs 3 | Drop degraded control, 4 vs 2 | Second collection day, 2 vs 2 |
|---|---:|---:|---:|
| Sterol synthesis, 16 genes | +1.08 | +1.20 | +1.03 |
| Uptake, *Scarb1*, *Ldlr* | +0.87 | +0.94 | +0.73 |
| Entry, *Star*, *Cyp11a1*, *Hsd3b1* | +0.20 | +0.45 | +0.55 |
| Conversion, *Cyp21a1*, *Cyp11b1* | +0.14 | +0.25 | +0.40 |
| Sterol minus cortical markers | +0.80 | +1.10 | +1.10 |
| Cortex minus medulla | +0.50 | −0.02 | −0.06 |
| Capsular and cortical maintenance markers | −0.10 | −0.15 | −0.31 |

- **Specificity.** Fifteen of sixteen adrenal sterol genes moved up. Leaving out one mouse gave +0.85 to +1.23. The exact p was 1/35 overall and 1/15 after removing the degraded control. The comparable testis and caput shifts were −0.09 and −0.20. Within the seven animals with all three tissues, the adrenal-minus-testis genotype contrast was +1.17 and adrenal-minus-caput +1.27, each p = 2/35. The direction is robust, though replication is limited.
- **Calibration.** With median-ratio normalized estimated gene counts the adrenal estimate was +1.17. In contrast, adrenal glycolysis, TCA, fatty-acid oxidation and lipogenesis scores shifted by +0.09, +0.26, +0.05 and +0.40 on the TPM scale. None of [5,000 abundance-matched reference sets](matched.tsv) reached the observed sterol contrast. These sets lack pathway co-regulation and contextualize magnitude only. They do not provide independent replication or a calibrated p value.
- **Composition.** Blood markers fell by 0.96. The cortex–medulla estimate depended on one control. Subtraction of the *Nr5a1*, *Mc2r*, *Mrap*, *Akr1b7* marker score attenuates but leaves a substantial sterol difference. Marker ratios cannot estimate cell fractions directly. The maintenance panel combines *Wnt4*, *Axin2*, *Lef1*, *Shh*, *Gli1* and *Rspo3*. Its leave-one interval crosses zero. The result offers little support for cortical depletion at this age. [Mouse adrenal spatial markers](https://pmc.ncbi.nlm.nih.gov/articles/PMC13740276/) and [aging Dax1-deficient mice](https://pubmed.ncbi.nlm.nih.gov/21733829/) motivate age-resolved follow-up in this distinct allele.
- **Source check.** The original adult project analysis identified elevated *Sqle*, *Mvd*, *Hmgcs1*, *Fdps* and *Lss* in adrenal, among other hits. Its adrenal *Nr0b1* estimate had adjusted p = .561. This is a comparison of pipelines on the same biological material.

## Could chronic ACTH explain the pattern?

We re-scored all 11 deposited adrenal arrays from [E-MTAB-5704](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-5704), six adult male mice exposed to sustained ACTH and five controls. [The study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5574282/) reported increased corticosterone. Table entries use the same available genes across platforms. Compare directions because RNA sequencing and microarray response scales differ.

| Panel | ACTH minus control, RMA | Dax-short minus control, log TPM |
|---|---:|---:|
| Early mevalonate, 6 genes | −0.02 | +0.82 |
| Later sterol synthesis, 8 genes | +0.69 | +1.21 |
| Cholesterol uptake | +0.79 | +0.87 |
| Lipogenesis | −1.12 | +0.40 |
| ACTH reception, *Mc2r*, *Mrap* | +0.93 | −0.10 |
| Cell cycle | +1.24 | +0.26 |
| *Srd5a1*, *Srd5a2* | −1.81 | +0.16 |
| Sterol minus cortex markers | −0.48 | +0.76 |

Late synthesis and uptake overlap. Lipogenesis, ACTH reception and sterol relative to cortical identity diverge. *Akr1c18* rose by 5.79 RMA units under ACTH but was undetected in all seven project adrenal prefixes. Deeper reads are needed before excluding this progesterone metabolism route. A generic sustained ACTH response is a partial explanation. The comparator cannot determine endogenous ACTH exposure here.

## Steroids, testis and the human question

The [conditional hormone join](../E11/README.md) uses normalized animal labels. The age group and codes agree, while an independent specimen log is missing. The [two-million-pair rerun](p4_rna_2M.txt) uses the original ten-gene sterol score for comparability. Within genotype, concordant minus discordant pairs for progesterone and adrenal sterol RNA totaled +1 of 9, p = 1.0. The minimum raw p across five panels was .483. Lower circulating progesterone in the pilot cannot identify a tissue source, conversion rate or cause of the sperm phenotype.

In testis, *Hsd3b1* and *Sult1e1* fell by 0.60 and 0.67, close to the decline in the *Insl3*, *Lhcgr* reference score (0.60). Relative differences were −0.005 and −0.072, or −0.23 and −0.30 using normalized counts. Leydig abundance or state may account for part of the signal. The *Cyp17a1*, *Hsd17b3* panel changed by +0.05. This does not establish general androgen deficiency. Independent cell counts, per-cell expression, and matched circulating and intratesticular steroids would discriminate these alternatives.

**Separate metabolic prediction.** In Dax-short, *Gk* rises in testis and adrenal and falls in proximal epididymis. The other six glycerol-related genes as a group shift by less than 0.12 log units in each tissue. A human deletion that disrupts GK activity instead predicts elevated free glycerol and a potential discrepancy between conventional and glycerol-blanked triglycerides. Persistent elevation after blanking would need a separate explanation. Test free glycerol, corrected triglycerides and residual GK activity independently of adrenal function. The human case cannot be classified from these mouse data. See [a human GK deficiency report](https://pubmed.ncbi.nlm.nih.gov/32832184/) and [the distinct mouse Gk loss model](https://pubmed.ncbi.nlm.nih.gov/9302256/).

**Next discriminator.** In the same age- and time-matched animals, compare ACTH, corticosterone, pregnenolone, progesterone and downstream products with adrenal free and esterified cholesterol and quantified cortical zones. Increased sterol transcripts with depleted stores and higher downstream products favors demand or conversion. Increased stores with lower downstream products favors impaired mobilization or use. Use independent animal replicates and record handling time. Analyze the pending plasma cohort separately.

## Reproduce

[Panel estimates](contrasts.tsv) include every marker set, normalization and leave-one range. [External comparison](acth.tsv) gives gene coverage and exact p values over all 462 assignments. The ArrayExpress archive supplies deposited RMA values. The Expression Atlas table maps probe identifiers to gene names. We drop multigene probes and average available probes per gene. Both files are checksum-verified. Ambiguous mouse symbols are removed, including *Aldoa*. The matched controls sample without replacement within each set from the nearest 100 protein-coding genes per target by mean transformed expression, using a fixed seed. Comparisons use estimated fragment counts for a sensitivity analysis, without transcript length offsets. These cannot replace a prespecified differential-expression fit.

Use Python with NumPy, pandas, Pillow and PyMuPDF. The last command requires authorized hormone reports. Keep the external input caches and project data outside public version control.

```bash
python panels.py /private/p2000k /private/features.tsv
python acth.py /private/p2000k
python ../E11/p4_rna.py /private/assay_directory /private/p2000k/gene_tpm.tsv
```
