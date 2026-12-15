# E11 · Adult Dax-short sperm and circulating steroids

> [Round 6](../E24/endocrine) revisits the hormone associations with complete sequencing depth in the same cohort.

**Even among motile sperm, the fraction moving progressively appears lower.** This result holds across every way of pairing the points in the two available motility panels. An endocrine cause remains unproven. These are adult males carrying the complex inversion allele. They do not establish a mechanism for fetal gonadal development in the deletion line.

## Motility

The project notebook (slides 128–129) reports four controls and five carriers. Each dot represents a mouse. All 20 between-group comparisons favor controls for each motility measure. These comparisons share animals. Exact two-sided rank tests use all 126 possible group assignments.

| Outcome | Control | Carrier | Raw p | Holm p |
|---|---:|---:|---:|---:|
| Any motility, mean ± SD | 41.4 ± 3.5% | 18.9 ± 3.8% | .0159 | .0476 |
| Progressive, mean ± SD | 26.2 ± 4.9% | 8.8 ± 2.9% | .0159 | .0476 |
| Concentration | units disputed | units disputed | .7302 | .7302 |

- The table reports 7.21 vs 6.13 million/mL, while the plot implies about 72 vs 61 with the same units. Rescaling both groups by ten preserves ranks. Obtain the counter export and dilution factor before quoting absolute concentrations. This small comparison cannot establish equivalent sperm production.
- Dropping any one animal preserves complete motility separation, but three-outcome Holm p then exceeds .05. The retreat deck adds immotility with a different adjustment. Immotility is the complement of total motility. Under a common family their adjusted p values must match. If these were the smallest raw p values across four or five tests, Holm p would be .0635 or .0794.
- Slide 114 describes a 23- vs 24-week pilot pair. Its estimates coincide with points in the later chart. Counting the pilot again would risk duplication. Omitting the two possible matches leaves differences of −21.7 and −18.2 percentage points, both unadjusted p = .057.

The plotted points have no shared mouse IDs. We digitized each panel independently and evaluated all 4! × 5! = 2,880 possible pairings of progressive and total motility within genotype. The group mean of each mouse's progressive percentage divided by its total motility percentage ranges from **63.1–64.4% in controls and 45.8–50.4% in carriers**. The carrier deficit is 12.7–18.5 percentage points, or 10.2–20.9 allowing independent ±0.2 percentage point reading error in each plotted input. The nominal rank p spans .032–.730 across pairings. This is a descriptive bound assuming the same mice in both panels. It is not a confidence interval.

Reciprocal mating reports describe plugs without pregnancies with affected males and successful breeding of carrier females with wild-type males. No denominators were recovered. The pilot also described clustering before fixation and abnormal head/neck morphology. Blinded, mouse-level counts are needed. **Prioritize paired viability, aggregation, morphology and progressive trajectories within the same animal**, retaining acquisition times, age and epididymal segment. A persistent deficit in viable, isolated sperm would distinguish impaired progression from viability loss and counting artifacts. Compare stages and segments to locate its onset.

## Steroids

Eight original September reports agree with notebook slide 131. Both collection days contributed two mice per genotype. Both batches were received on the same date, six and one calendar days after collection. The reports do not establish matrix, storage conditions, assay method or mouse validation. Retain the laboratory's unavailable results as missing.

| Measurement | Control | Carrier | Interpretation |
|---|---:|---:|---|
| Progesterone, mean nmol/L | 37.33 | 12.63 | Lower in 15/16 comparisons, pooled exact p = .057 |
| First day means | 29.50 | 16.05 | 3/4 comparisons lower |
| Second day means | 45.15 | 9.20 | 4/4 comparisons lower |
| Estradiol available | 0/4 | 4/4 | No comparison |
| Testosterone available | 1/4 | 1/4 | Insufficient replication |

Across all 36 reallocations preserving genotype counts by collection day, p = .111 with pooled ranks and .167 using ranks within day. Sample size and handling limit inference. A separate November plasma cohort comprised five controls and six carriers. Transfer was confirmed, but no results were recovered by 15 December. Do not pool the batches. A matched steroid panel with upstream and downstream products would help distinguish reduced input from increased conversion. A single circulating measurement cannot locate the source or measure flux.

## Conditional link to adult RNA

All eight assay codes match [E09](../E09/README.md) after normalizing genotype prefixes and retaining the numeric code. Testis and proximal epididymis have eight matches each and adrenal has seven. Project correspondence links the age groups. A specimen chain of custody was unavailable. The sperm dots cannot be linked to these mice.

Using the first 500,000 fragment pairs per library, we compared the mean log₂(TPM + 1) across genes in each panel. The carrier minus control median adrenal sterol score rose by 0.86 log units and by 1.22 after excluding a degraded control. Despite the lower group progesterone, higher sterol expression within genotype did not predict lower progesterone. Concordant minus discordant pairs totaled +3 of 9, exact p = .583. Across five adrenal and testicular scores, the smallest within-genotype p was .483, all Holm p = 1. The exact tests permute hormone values within genotype, with a further date-restricted check. With only three or four animals per group, a null result offers little discrimination. Recheck the specimen key before individual-level inference.

## Reproduction

The [sperm and hormone audit](audit.txt) and [RNA association screen](p4_rna_500k.txt) contain aggregate results. Use Python 3.11+, NumPy, Pillow and PyMuPDF. With authorized inputs run the following from this folder.

```bash
python audit.py slide129.png assay_directory
python p4_rna.py assay_directory gene_tpm.tsv
```

Use the original 1600 × 900 notebook slide PNG, the eight assay PDFs alone in a directory, and E09's gene TPM matrix. The [digitizer](audit.py) targets this precise slide geometry. The [panel definitions and test](p4_rna.py) include the adrenal QC exclusion. All exact tests assume label exchangeability under the respective null. Litter, batch and age matching could not be independently verified.
