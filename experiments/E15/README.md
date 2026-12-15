# E15 · Does the caput look deprived of testicular signals?

> [Full-depth check](../E21) confirms a near-zero shared luminal response. [Regional reference mixtures](../E26) test the anatomical alternative.

**The large *Gk* decline is real at this depth, but the rest of the luminal response does not follow it.** In the public perturbation series, the glycerol kinase gene (old symbol [Gyk](https://www.ncbi.nlm.nih.gov/gene/14933)) falls in all three perturbations. It would be easy to overinterpret this one match. The other genes provide a stringent test.

## Cross-study challenge

We read all 18 normalized FPKM columns of [GSE247764](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247764), with three samples per condition, and compared them with four controls and four Dax-short carriers. We required mean expression ≥1 within each dataset and excluded the candidate locus from signatures. 11,387 unambiguous shared symbols passed. Contrasts are differences of mean log₂(expression + 1) within each study. TPM and FPKM values are never pooled.

| Check | External response | Inversion carrier minus control at 2M pairs |
| --- | --- | --- |
| 452 genes selected **only** by at least one log unit decrease after unilateral surgery | Median −1.78 in *Nell2* knockout, −1.85 after bilateral surgery | Median −0.018 |
| 329 genes decreasing ≥1 log unit in all three | Median −1.90 unilateral, −2.17 knockout, −2.17 bilateral | Median −0.008. Mean signed deficit +0.014, exact mouse p = .83 |
| 214 genes decreasing ≥1 only after bilateral surgery, both other changes ≤0.35 absolute | Enriched for possible endocrine dependence, other effects of surgery remain | Mean deficit +0.075, exact p = .143. Direction stable under mouse omission |

Unilateral surgery uses the contralateral side. Bilateral uses sham. Knockout uses matched WT. The top 35 up and 35 down in each contrast also showed little concordance. Bilateral minus unilateral and sham minus contralateral were sensitivity comparisons. In the carrier series *Ovch2*, *Adam28*, *Lcn8* and *Lcn9* changes were **+0.13, +0.13, +0.14, +0.06**. Reduced *Gk* alone cannot identify signal loss. A partial, earlier or protein-level defect remains possible.

## Mixtures and robustness

We aggregated raw [GSE145443](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145443) counts by original region and cell annotation. Among genes with mean project abundance ≥1 TPM we selected up to 25 markers per group with ≥50 reference counts per million and at least twofold specificity after adding five CPM. We excluded the locus. Reference *Gyk* counts occur in both principal and non-principal compartments. *Nr0b1* has no retained row in this atlas, which cannot establish absence.

Each of 12 separate models adds **one** nuisance score to genotype. Scores span caput, corpus, three caput principal-cell types, clear/narrow and basal cells, postmeiotic, flagellar and testis-enriched markers and two perturbation panels. Across models the carrier–control coefficient ranges from +4.00 to +4.18 for *Nr0b1* and −1.89 to −1.65 for *Gk*. The postmeiotic score correlates with genotype (r = .77). Eight mice cannot identify simultaneous contributions or distinguish mediators from confounders. Dissection variation remains credible. A corpus signal looks unusual against matched genes but is unstable across animals.

[Scores at 2M pairs](scores2.tsv) · [Covariate checks](control2.tsv). Scores are means of signed log values. Positive perturbation scores mean greater resemblance. Mouse p values enumerate all 70 balanced assignments using absolute differences. Gene tails compare 5,000 random panels drawn with replacement from the nearest 100 positions in pooled abundance rank, centered on the simulated median. These are exploratory comparisons. Correlated genes do not supply additional mice. In a code audit we corrected a draft equality-only permutation calculation and simultaneous two-mouse omissions. The final script tests absolute tails, ties and single-mouse omissions.

## Reproduce

Download the public XLSX from GSE247764 and both processed TSV.GZ files from GSE145443. In that directory run the following with NumPy, pandas, SciPy and the restricted [E09](../E09) TPM file.

```bash
python public_xlsx.py
python atlas.py
python compare.py /path/to/p2000k/gene_tpm.tsv scores2.tsv control2.tsv
```
