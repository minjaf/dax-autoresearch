# Hemoglobin features changed the interpretation of fetal Sertoli cells

The initial 330-feature classifier assigned 95% of the 44,093 project cells to Blood, including 5,395 of 6,570 cells previously annotated as early or later Sertoli. Seven Hba/Hbb-family genes had entered the classifier. We excluded those gene families, refit on the same six public XY gonad captures, repeated validation and remapped the four project mice. We added this sensitivity test after seeing the initial classifications. Both fits withheld *Nr0b1*, *Sox9* and *Gk* and compared the same two deletion mice with two controls.

| Readout | Initial transfer | Hba/Hbb-excluded transfer |
| --- | ---: | ---: |
| Accuracy in held-out public captures, counting uncertain calls as misses | 89.5–93.1% | 90.5–94.1% |
| Accuracy when holding out an entire developmental stage | 81.3–89.0% | 82.6–89.5% |
| Project cells called Blood / Sertoli / uncertain | 41,861 / 758 / 913 | 8,152 / 8,678 / 11,714 |
| Original manual early or later Sertoli cells recovered | 752 of 6,570 | 6,060 of 6,570 |
| Original custom majority-vote Sertoli cells recovered | 739 of 2,246 | 2,176 of 2,246 |
| Mean Sertoli *Nr0b1* CP10k, deletion / control (equal mouse weights) | 0.0581 / 0.0918 | 0.0598 / 0.0644 |
| Range of four individual deletion–control contrasts in mean Sertoli *Nr0b1* CP10k | −0.0515 to −0.0160 | −0.0254 to +0.0161 |

After excluding Hba/Hbb genes, *Nr0b1* detection in assigned Sertoli cells remained lower in both deletion mice (1.09%, 1.35%) than in both controls (1.66%, 2.15%). Mean expression spanned both directions across individual animal pairs. Mean Sertoli *Sox9* also spanned both directions in both models. The observed detection-frequency difference needs independent replication. Results from four gonads do not establish the size or cause of a genotype effect.

The high-depth control had median reported UMIs of 5,987, versus 1,668–1,770 elsewhere. With the Hba/Hbb-excluded model, raw Sertoli proportions were higher in both deletion mice than in either control. Standardizing to common UMI-bin weights removed this ordering. The percentages describe recovered cells. All retained cells had an existing singlet flag and mitochondrial expression below 10%. These QC values cannot determine how much ambient erythroid RNA is present.

The reference supporting-like lineage had zero initial project assignments and 1,607 after Hba/Hbb exclusion. Neither number establishes the presence, abundance or anatomy of a rete compartment. Of 20,860 query genes and 26,397 reference gene rows, 18,497 symbols matched unambiguously. For the initial fit 15,806 were eligible. The [methods](README.md) and [public reference validation](reference-validation/) give the training design, source and scoring thresholds.
