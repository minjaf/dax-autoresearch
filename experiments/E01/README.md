# E01. Broad fetal gonad lineage transfer

A genotype-blind classifier used mouse fetal XY gonad cells with labels released by Mayère and colleagues. The project data contain four Dax+Long embryonic male gonads, two deletion carriers and two controls. A mouse is the unit for genotype comparisons. In the source records, “day 15” and E15.5 both appear. These records do not establish the exact developmental age. [Public reference dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184708) · [Mayère et al., 2022](https://doi.org/10.1126/sciadv.abm0972)

[Findings and sensitivity analysis](summary.md)

## Method

1. Select XY captures at E12.5, E13.5 and E16.5 from GSE184708. Use the author field `Annotation_R` and capture identifier `orig.ident`. Combine early and late supporting-like labels, early and late interstitial progenitor labels, and surface and coelomic epithelial labels. A lineage must have at least ten cells in at least three of six captures. Within eligible capture–lineage groups, sample up to 125 cells with seed 184708. This balances the training set. Its lineage frequencies have no biological interpretation. Capture-held-out accuracy measures performance across preparations. Individual donor identities were unavailable within the capture labels.
2. Normalize public reference counts to log(1 + expression per 10,000). Use the project object's full existing log(1 + expression per 10,000) sparse matrix. The private object lacks a verified integer UMI layer. Match symbols exactly, exclude ambiguous reference names, and withhold 24 outcome/nuisance genes including *Nr0b1*, *Sox9*, *Gk*, *Wnt4* and major steroidogenic outcomes. Mitochondrial, ribosomal and selected sex-linked features are also excluded.
3. For each reference lineage, compute the equal-capture mean log profile. Choose up to 30 features with expression above 0.15 and positive separation from the highest competing lineage, ranked by separation divided by 0.12 plus the root mean within-lineage capture variance. Center and normalize each capture–lineage profile across the union of selected features. Average within lineages with equal capture weights, then normalize each final template.
4. Score individual project cells by centered cosine similarity to each reference template. Call a lineage if the top score is at least 0.15, exceeds the second-best score by 0.03, and at least five panel genes were detected. Thresholds were specified before viewing the project predictions. `uncertain` is reported explicitly. Separately, leave out each capture, then each entire stage, refit feature selection and templates and score individual held-out reference cells. No project labels, genotype, QC values, or project gene-expression outcome enter the training or validation. The overlap in gene names harmonizes the input feature spaces.
5. After prediction, compare against the original manual, custom majority-vote, custom independent-call and default annotations. Project correspondence identifies the previously requested training object as the [Neirijnck et al. adrenogonadal reference](https://pubmed.ncbi.nlm.nih.gov/36862551/), with publicly deposited data under [GSE156176](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156176). The project analyst later confirmed receiving author-supplied data for custom training, and the object's label names match that publication. E01 uses a different accession, GSE184708. The studies share authors; the previous fitted model and file checksum were unavailable for comparison.
6. Report per-mouse composition with denominators including uncertain cells. For a second estimate, average the four within-mouse UMI-bin distributions to derive common weights, retaining bins with at least 30 cells in every mouse. Apply these weights to each animal’s within-bin rates. Show all four deletion–control pairwise contrast bounds and the range obtained by omitting one mouse. Gene expression is mean CP10k across all cells assigned the indicated lineage within each mouse; the detection fraction is reported alongside it. Effects are descriptive and use equal mouse weights. No cell-level significance test was performed. Conclusions about absolute tissue abundance require a design that addresses tissue dissociation, capture and sampling.

## Reproduction

Use a little-endian machine with Python, NumPy, pandas, SciPy, gzip and a C++11 compiler. Extract the private query object to `QUERY` with memory-mapped CSR arrays (`raw-csr/data.npy`, `indices.npy`, `indptr.npy`, `shape.json`, empty `complete` marker), `raw-var-names.tsv` with a header, and `observations.tsv` in matching original order. The private design TSV has columns `mouse`, `public_mouse` and `group`, with two mice in each of `control` and `deletion`. Private cell-level calls are retained in the query folder. The public package contains code, public reference validation, and a compact project summary. The detailed mouse-level results and private source material are retained separately.

```sh
set -euo pipefail
python fetch_reference.py REF
python select_reference.py REF
c++ -O3 -std=c++11 filter_matrix.cpp -o REF/filter_matrix
gzip -dc REF/GSE184708_raw_counts_gonad_all_samples_XX_XY_E10_to_E16.mtx.gz \
    | REF/filter_matrix REF/selected_reference.tsv > REF/selected.bin
python transfer.py REF QUERY DESIGN.tsv results
python report_tables.py results
python transfer.py REF QUERY DESIGN.tsv no-globin --exclude-globin
python report_tables.py no-globin
```
