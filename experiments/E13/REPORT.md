# E13 · Which signals can each allele perturb?

**The two mouse alleles change the same accessible intervals in different ways.** The long deletion removes two internal XY Sertoli peaks. The short rearrangement keeps both, reverses them and increases their linear distances from *Nr0b1*. Neither allele cuts the reference *Nr0b1* promoter. A change of target or timing is plausible. Distances cannot assign an enhancer to a gene.

## Evidence for the alleles

Targeted founder amplicons aligned to mm39 contain a recurrent deletion junction. Of 364 qualifying split read ends, 361 support the same pair of alignment boundaries (296 read names). Those boundary positions translate to mm10 chrX [85,715,059, 86,073,758), a span of 358,699 bp. Typical query alignments overlap by 2 bp, so the precise junction representation could shift. A separate inversion assay in this founder has 248 of 249 ends supporting an opposite-strand join. The founder can carry multiple alleles. Amplicon reads cannot estimate their frequencies, phase the joins or prove transmission. **Verify the deletion junction in the sampled descendants.** The original long design and a ±2.5 kb sensitivity check give the same peak classifications.

The short allele has independent alignment and reconstruction evidence for A+, C−, E−, F+. In mm10 the successive boundaries are 85,784,511, 85,785,433, 85,789,140, 85,790,463 and 86,073,760 (BED conventions). Loss of B and D removes 2,245 bp. Reversal of C and E affects 287,004 bp in total. The founder inversion assay above is a separate observation.

|Feature|Long deletion model|Short model|
|---|---|---|
|*Gk*|Partial loss, 6 of 8 M25 transcription starts removed at founder boundaries|Gene and accessible promoter retained|
|*Tasl*, *Gm14762*, *Samt3*|Canonical spans lost|Canonical spans reversed together in E|
|Predicted *Tasl* XM_011247682.2|Lost|First exon outside E, subsequent exons and coding sequence reversed in E|
|[E03](../E03/REPORT.md) internal XY Sertoli peaks P2 and P3|Both lost|Distance to *Nr0b1* rises from 215 to 304 kb and from 157 to 363 kb|
|Proximal P4 and promoter P5|Retained|Retained|

The extended *Tasl* model places a 72 bp first exon in the *Gk* promoter peak P1. It is a predicted isoform. In the short model its downstream exons have the opposite orientation. Test splice support directly before interpreting gene-level RNA. *Samt3* remains intact in this model. Check its expression and nearby genes separately from *Nr0b1*.

## Human reporter evidence

The reporter panel probes a subset of the human locus. Fourteen genomic blocks in its reference exactly match hg38. Among the five E03 peaks, only P1 has aligned reporter bases in the UCSC hg38-to-mm10 chain (1,285 of 1,324 bp). **The assay does not resolve whether P2 or P3 regulates *Nr0b1*.** Relative P1 signal in the two DAX-vector RNA libraries is −0.89 and −0.74 log2 versus median DNA. On collapsing repeated fragment coordinates the midpoint estimates span −0.21 to +0.01. This weakens the case for repression.

Of 266 complete 250 bp bins, seven exceed twofold relative RNA coverage against every one of six DNA libraries in both usable DAX-vector RNA libraries. Two fall in lost blocks and five in retained blocks. All seven are also positive in a second vector. No bin sustains twofold across both RNAs and three DNA controls after collapsing duplicate coordinates. The strongest contiguous retained pair is **block 08, offsets 2,000–2,500**. Its full block trends negative. Prioritize this local signal for comparison to human developmental chromatin, with the matched promoter and flanking windows as controls. There is no direct evidence here of promoter specificity, a native contact or an allelic effect.

## What would discriminate the models?

- If a developmental *Nr0b1* regulatory deficit is shared, matched-stage deletion and inversion gonads should show the same early direction in the same cell type. An isolated adult *Gk* shift cannot establish this link.
- Use embryo-specific labels to compare local contacts in the reported six WT and four deletion Hi-C preparations. Resolve breakpoint and copy-number effects before comparing contact frequencies. Both submitted accessibility libraries were labelled WT, so they cannot estimate genotype differences. This is a library manifest, with no mutant contact result verified.
- In the human cell-model record, the larger HepG2 deletion did not show the predicted qPCR increase in *NR0B1*. U87 had weak or absent baseline expression. Neither model resolves the sign in human fetal gonad or adrenal tissue. Separate an effect of glycerol kinase disruption from any proposed change of *NR0B1* dosage.

[Analysis and controls](METHODS.md) · [Junction read counts](junctions.tsv) · [Gene status](genes.tsv) · [Peak geometry](peak_geometry.tsv) · [Reporter regions](reporter_blocks.tsv) · [Windows](reporter_windows.tsv) · [Midpoint sensitivity](reporter_midpoints.tsv)
