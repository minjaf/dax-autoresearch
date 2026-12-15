# E09 · Adult Dax-short RNA across three tissues

> [Complete 23-library analysis](../E21) supersedes the early sequencing estimates below.

**Preliminary, round 4.** In eight adult males, the inversion coincided with opposite changes in *Nr0b1* and *Gk* between the testis and proximal epididymis. The pattern raises a hypothesis of tissue-dependent local regulation. It cannot identify a specific enhancer or resolve cell composition. This complex mouse inversion allele is distinct from the embryonic deletion and the human rearrangement.

| Tissue and gene | Control mean TPM | Inversion mean TPM | Change in mean log₂(TPM + 1) | Supporting comparisons |
|---|---:|---:|---:|---:|
| Testis · *Nr0b1* | 14.12 | 5.03 | −1.28 | 16/16 lower |
| Testis · *Gk* | 0.17 | 3.88 | +1.75 | 15/16 higher |
| Epididymis · *Nr0b1* | 0.00 | 10.98 | +3.44 | 16/16 higher |
| Epididymis · *Gk* | 48.83 | 15.09 | −1.65 | 16/16 lower |
| Adrenal · *Nr0b1* | 2.11 | 2.44 | +0.14 | 7/12 higher |
| Adrenal · *Gk* | 4.89 | 5.82 | +0.70 | 8/12 higher |

The 16 comparisons use four animals per group. They describe ordering and share mice. For each mouse we subtracted testis log₂(TPM + 1) from epididymis log₂(TPM + 1). The inversion–control difference in these paired contrasts was **+4.72 for *Nr0b1*** and **−3.40 for *Gk***. Leaving out one mouse at a time gave +4.48 to +5.18 and −3.67 to −3.13, respectively. *Tab3* and *Samt3* intervals crossed zero. For the two leading genes, two of 70 possible genotype label assignments gave equally large absolute contrasts. This post hoc comparison has no multiple-testing correction.

## Tissue context

Each score is the median of within-tissue centered log₂(TPM + 1) across the genes listed in [r4_modules.py](r4_modules.py). Contrasts are inversion minus control. The first two principal components explained 60.0% and 15.9% of variation. All 23 samples were closest to their expected tissue centroid after excluding themselves.

| Tissue · module | Contrast | Range after omitting one animal |
|---|---:|---:|
| Epididymis · *Tnp1*, *Prm1* | +2.17 | +1.86 to +2.49 |
| Epididymis · *Crisp1*, *Gpx5* | −0.03 | −0.09 to +0.06 |
| Epididymis · acidification | +0.18 | +0.07 to +0.22 |
| Testis · *Tnp1*, *Prm1* | −0.12 | −0.16 to −0.07 |
| Testis · *Akap4*, *Odf2* | −0.05 | −0.07 to −0.03 |
| Testis · Sertoli | +0.15 | −0.02 to +0.29 |
| Testis · Leydig | −0.22 | −0.36 to −0.07 |
| Adrenal · steroid synthesis | +0.22 | −0.19 to +0.50 |
| Adrenal · steroid synthesis, degraded control removed | +0.50 | +0.03 to +0.98 |

## Interpretation limits

- All numbers above use the first **500,000 paired fragments per library**. The epididymal carrier *Nr0b1* estimate rests on roughly 3–12 assigned fragments per library. Epididymal *Tnp1* and *Prm1* each have at most six. Read prefixes can have sequencing-order bias. Low counts and zero TPM require full-depth checks, especially for testicular *Gk* and adrenal *Nr0b1*.
- Proximal epididymis was unwashed. Sperm RNA carryover, changes in epithelial composition, and shifted segment boundaries remain plausible. Spatial localization and unique locus-specific read evidence would help separate these explanations.
- Adrenal samples comprised four inversion mice and three controls. One other control failed library QC. Excluding the sequenced degraded control left two controls and changed *Nr0b1* from +0.14 to −0.54 and *Gk* from +0.70 to +0.30. Adrenal direction is uncertain.
- Testis *Nell2* and *Nicol1* and epididymis *Ovch2* and *Adam28* showed small positive contrasts. Epididymal *Etv4* decreased while *Etv1* and *Etv5* increased. The RNA panel gives little support for broad loss of lumicrine signaling. Protein activity remains open.

## Reproduction on authorized data

Use Python ≥3.11 with NumPy and pandas, Kallisto 0.51.1, and [GENCODE mouse M25](https://www.gencodegenes.org/mouse/release_M25.html). Put the 46 cleaned PE100 FASTQ files in a private fastq directory as SAMPLE_1.fq.gz and SAMPLE_2.fq.gz, and keep the vendor md5.txt manifest locally. The sample allowlist in quantify.py encodes animal ID and tissue. The same animal can supply several tissues. The leading c denotes control and d denotes inversion. Tissue suffixes ad, ep and t denote adrenal, epididymis and testis.

```bash
bash prepare_m25.sh
python quantify.py --strand rf --pairs 500000 --output p500k
python bulk_profile.py p500k
python locality.py p500k
python r4_modules.py p500k
```

The strandedness pilot used 100,000 pairs for one control per tissue. R1 antisense gave 91.1–92.3% pseudoalignment compared with 3.9–4.5% for R1 sense. In the 23-library screen, pseudoalignment was 90.9–93.1%. All 23 libraries had their strongest log-expression correlation with a library of the same tissue. Gene TPM and estimated counts are sums over versioned transcript IDs. M25 names *5430427O19Rik* and *Gm1673* correspond to [*Tasl*](https://www.informatics.jax.org/marker/MGI:1918648) and [*Nicol1*](https://www.ncbi.nlm.nih.gov/gene/381633), respectively. For the complete libraries, omit --pairs, set --output full, and pass full to each downstream script. Full runs verify vendor MD5. Prefix runs validate matching names and lengths and record a SHA-256 digest for each mate.
