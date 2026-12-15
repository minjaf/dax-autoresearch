# GSE288206 audit, counting and state definitions

[Primary study](https://doi.org/10.7554/eLife.96591) · [Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11893106/) · [Supplement 1](https://cdn.elifesciences.org/articles/96591/elife-96591-supp1-v1.docx) · [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288206) · [mm10 metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8761236) · [fragment files](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE288nnn/GSE288206/suppl/filelist.txt)

## Provenance and labels

Each age and sex has two library preparations from separate gonad pools, described by the authors as technical replicates. The supplement reports pools of 3–19 pairs. The pool is the unit for all comparisons. The same R number across ages has no pairing meaning.

The GEO matrix barcode totals conflict with six supplementary counts. E11-M-R2 and E12-F-R2 match each other's supplement entries. Both E13.5 replicates match the opposite sex in the supplement. We retained the GEO labels after inspecting *Xist* and four Y markers. All four E13.5 libraries clearly support the GEO sex assignment. E11.5 XY has the highest whole-pool *Sry*, while *Nanos2* in XY and *Stra8* in XX are highest at E13.5. These trends support the broad chronological ordering. Exact collection ages cannot be certified independently.

- The pool check uses all barcodes. A Y marker is supported with ≥20 positive barcodes. At least three supported Y genes and a summed Y signal over four times *Xist* give M. F requires fewer than two supported Y genes and *Xist* over four times Y. E11-F-R1, E11-M-R1 and E12-F-R2 show mixed signatures. Library admixture, barcode effects and doublets remain possible.
- The barcode sensitivity uses ≥2 *Xist* UMIs and zero Y, or ≥2 summed Y UMIs and zero *Xist*. Restriction to marker-concordant nuclei can favor high-depth cells. Mixed signatures are a QC warning and cannot establish a developmental phenotype.

## RNA and ATAC analysis

The 12 matrices have 104,015 barcodes, 32,285 RNA features per pool, and different ATAC peak sets. Technical filters retain 77,719 nuclei (1,000 < RNA counts < 25,000, mitochondrial fraction < 25%, 1,000 < ATAC peak counts < 100,000). We used deposited counts. The full publication workflow also uses doublet and ambient correction, nucleosome signal and TSS enrichment. Those steps were not reproduced here.

[Panels](summarise.py) assign the state with the most distinct detected markers, requiring two or more and no tie. Testis and ovary support additionally require a gonadal core marker. A weakly specified group with at least two core markers including *Emx2* or *Lhx9* and at most one hit in each panel is called precursor-like. All other unassigned nuclei are retained in the background. *Nr0b1*, *Gk*, *Wnt4*, *Sox9* and *Tbp* do not enter these definitions. These are marker-enriched states. Independent lineage labels and lineage tracing would be needed to validate developmental relationships. Counts per million are calculated from summed UMIs in each pool and state. A value of zero means no detected molecules after filtering. The exploratory symbol *Tasl* was absent from the feature names and is excluded from all results.

For each GEO library, the Tabix linear index located compressed blocks covering mm10 chrX 85,700,000–86,250,000. We verified records beyond both ends. We counted 141,142 local fragment records linked to QC-passing nuclei. Every fragment row counts once irrespective of PCR read support. An overlap requires positive intersection with a fixed [E14 window](../E14/atac.tsv). Different library peak calls do not restrict this measurement. Each state is compared against all other nuclei in its own pool. The local denominator captures regional depth, while the alternative total peak-count denominator depends on the library peak set. Neither estimates absolute accessibility. Missing ratios have zero denominator or no data. For interval 106675 we also compare distinct positive barcodes per nucleus and fragments with a left or right endpoint inside the window. In the robustness table, endpoints count qualifying fragments once.

## Re-run

Use a clean working directory with a subdirectory for the E17 code. Place [GEO series files](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE288nnn/GSE288206/suppl/) in the parent directory of the code. Use all 36 files matching GSE288206_E{11,12,13}-{F,M}-R{1,2}.{barcodes.tsv,features.tsv,matrix.mtx}.gz. Copy the E14 atac.tsv there too. From the code directory, run the following commands with Python 3.10+, Bash and a C++17 compiler with zlib. Fragment retrieval needs HTTPS byte-range support. Intermediate barcode files stay local.

```bash
python3 fragments.py
bash run.sh
python3 check.py
```

The extraction script reuses existing reduced files. Use a fresh working directory if the marker list or input matrices change.
