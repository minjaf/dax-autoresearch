# E22 · Source and validation notes

The project inputs are private. This folder contains tools and aggregate outputs. The analysis uses two XY control embryos and two XY long-deletion embryos. Each embryo supplies one library. All stages of selection refer to that same set of animals.

## Counting

We parsed eight original integer Matrix Market files, joining feature and barcode tables independently for each animal and each selection. There were 9,151,260 raw barcode columns, 47,613 vendor-called cells and 44,093 cells shared with the annotated object. Removing only the library suffix from annotated barcodes recovered every retained identifier. Counts for called barcodes matched between raw and vendor-filtered files for every requested analysis gene and total library size. The raw matrix includes a large background population and is not an estimate of whole-organ abundance.

[expression.tsv](expression.tsv) shows total UMIs and positive barcodes per group. Empty gene columns mean the source feature was absent. Means average the two animal-level CPM estimates, calculated over all UMIs in the corresponding stratum. The four pairwise directions share embryos. Ties count in neither direction. The two UMIs in deletion cells retained by the project are based on the original matrices, not a reconstruction from normalized values.

The manual states use original labels. For an independent sensitivity analysis, the supporting gate requires at least two of *Amh*, *Dhh*, *Ptgds*, *Fgf9* and *Sox8*, plus at least one of *Gata4*, *Wt1* and *Nr5a1*. We exclude high interstitial or steroidogenic marker scores. The interstitial gate requires two of *Tcf21*, *Col1a1*, *Pdgfra* and *Nr2f2*. The steroidogenic score counts detected *Cyp17a1*, *Star*, *Cyp11a1*, *Insl3* and *Hsd3b1*. The broad steroid gate can include adrenal cells. The gates were applied directly to vendor counts. They exclude all five locus and sex-development targets tested by alignment. *Amh* detection serves as a sensitivity split within a panel that includes *Amh*, so this split is not an independent maturity estimate. Uncalled low-UMI droplets are a descriptive background check only. No contamination fraction was assumed.

## Alignment checks

Each of the four coordinate-sorted BAMs has a matching BAI with chrX length 171,031,299 in its BAM header. We read compressed blocks by indexed HTTP ranges at five [M25 gene spans](../E03/transcript_tss.tsv). Each projected record required an aligned base in the span. The SAM projection keeps alignment fields and selected tags, omitting names, sequences and qualities. The counters exclude unmapped, secondary and supplementary records.

Strict support requires exact GN assignment, NH=1 and numeric MAPQ ≥30. MAPQ 255 passes this numerical screen and carries no calibrated probability. Unique assignment refers to the reported alignment and gene annotation. It does not exclude every possible paralog or unrepresented genome. Molecules collapse by barcode and UMI, and a CIGAR N flags a junction-spanning read. The bead barcode translation file links BAM tags to the matrix identifiers, sometimes merging several beads. [mapping.tsv](mapping.tsv) separates unmerged beads, translated cells, vendor-called cells and rejected barcodes. The stages overlap and must not be added. All five genes show agreement between strict called molecules and available vendor counts. An absent *Tasl* row is handled separately from zero independently assigned reads.

## Reproduction on authorized data

Run in a private working copy with Python 3.10+, Bash, a C++17 compiler and zlib. Use two deletion directories followed by two controls, named to match the mouse field in observations.tsv. Put raw_matrix and filter_matrix under each with features.tsv.gz, barcodes.tsv.gz and matrix.mtx.gz. Compress uncompressed inputs without changing their contents. Include the corresponding barcodeTranslate.hex.txt, anno_decon_sorted.bam.bai and a local bam.url file per animal. Use a clean directory to avoid reusing earlier intermediate counts.

```bash
umask 077
set -- DEL_A DEL_B WT_A WT_B
bash process.sh "$@"
python3 pools.py observations.tsv "$@"
python3 slices.py "$@"
python3 validate_sam.py "$@"
python3 trace.py observations.tsv "$@"
python3 report.py "$@"
python3 check.py
```

The aggregate [check](check.py) also runs on the two public tables alone. All intermediate barcode and alignment files, paths and per-animal outputs should remain private.
