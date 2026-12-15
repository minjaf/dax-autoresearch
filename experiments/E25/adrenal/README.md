# Human fetal adrenal replication

[Mayama et al.](https://doi.org/10.1016/j.stem.2026.02.002) deposited [GSE291218](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291218). We selected the six primary fetal adrenal libraries at 5, 6, 8 (two), 17 and 19 weeks postfertilization. The study also includes adult and stem-cell-derived samples. Those are excluded. These ages use a different convention from the gestational weeks in [E19](../../E19). No sex or independent donor pairing was assumed. We use the public, processed count matrices only.

## Criteria chosen before comparing outcomes

- For each gene, require higher depth-standardized detection in the steroidogenic population than **both** vascular and stromal populations in the same library. At least three libraries must be eligible, with ≥80% favoring the steroidogenic group under both broad and stringent gates. Repeat without week 5 and require ≥80% consistency in the remaining eligible libraries.
- Test the fetal-like versus definitive-like expression contrast separately, with the same replication rule. These gates compare mutually exclusive SULT2A1-positive and CCN3-positive profiles within the steroidogenic population. They do not establish spatial location.
- Use the [E19 gate definitions](../../E19/human.py) unchanged. Steroidogenic profiles detect at least two of STAR, CYP17A1, CYP11A1 and HSD3B2, excluding strong immune, endothelial and germ-cell profiles. The stringent subset additionally requires ≥2 UMIs each for STAR and CYP11A1 and excludes CHGA, TH, PTPRC or PECAM1 detection. Stringent zonal profiles require ≥2 UMIs of their positive marker.
- Eligible populations contain ≥25 cells with ≥1,000 UMIs. Within a cell use the exact [probability of detecting a gene in 1,000 UMIs](../../E19/detection.py), then average across eligible cells in that population. Each library contributes one direction. Cells do not provide independent replication.
- The primary filter matches E19, >200 and <4,500 detected genes and <15% mitochondrial UMIs. A second filter accommodates deeper capture with 2,000–10,000 genes, ≤25% mitochondrial and ≥10^3.8 total UMIs. This approximates the new study's general rule. Its sample-specific cutoff aliases cannot all be mapped directly from the public matrix names.
- The week-5 archive includes a parallel mouse alignment. Match barcodes exactly, require human UMI totals greater than twice the corresponding mouse totals, and exclude unmatched barcodes. The sensitivity comparison drops this library entirely.

## Run

Place the public [count archive](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE291nnn/GSE291218/suppl/GSE291218_RAW.tar) and [sample metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE291nnn/GSE291218/soft/GSE291218_family.soft.gz) alongside these scripts. With NumPy, SciPy and h5py and E19 present in the same checkout, run `python ../checks.py`, `python validate.py`, then `python summary.py`. See [QC](samples.tsv), [detection by library](detection.tsv) and [matched partition comparisons](contrasts.tsv). The 10x matrices cannot establish mapping uniqueness or enzyme activity.

## Results

Of 53,907 candidate barcodes, six failed the human-to-mouse rule at week 5. The E19 filter retained 20,328 cells and the deeper filter 32,901. The primary stringent cortex comparison loses week 5 (13 eligible cortical cells). With the deeper filter, week 17 instead lacks stromal coverage (23 cells). The [complete table](contrasts.tsv) includes both checks and the sensitivity excluding week 5.

| Population predicted higher | Comparator | NR0B1 | GK |
|---|---|---:|---:|
| Steroidogenic cortex | Higher of vascular and stroma | 6/6 | 6/6 |
| Stringent cortex | Higher of vascular and stroma | 5/5 | 5/5 |
| Steroidogenic cortex, deep filter | Higher of vascular and stroma | 5/5 | 5/5 |
| Stringent cortex, deep filter | Higher of vascular and stroma | 5/5 | 5/5 |
| Fetal-like | Definitive-like | 2/5 | 4/5 |
| Stringent fetal-like | Stringent definitive-like | 2/3 | 2/3 |
| Fetal-like, deep filter | Definitive-like | 3/5 | 4/5 |
| Stringent fetal-like, deep filter | Stringent definitive-like | 4/4 | 3/4 |

Steroidogenic enrichment replicated. The primary median advantage over the larger control value was 6.54 percentage points for NR0B1 and 0.70 for GK. GK also appeared in immune profiles and exceeded immune detection in only three of six libraries. The primary cortical gate detected neither GK2 nor GK3P, but the matrices cannot exclude ambiguous alignments. TASL was lower in cortex than in immune profiles in all six libraries. Neither NR0B1 nor GK met the stronger criterion for preference between cortical programs.
