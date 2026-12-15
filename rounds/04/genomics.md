# Round 4 | Testing tissue-specific regulatory disruption at the NR0B1 locus

## Mechanistic assessment

The strongest working model separates three consequences of the human complex deletion. Loss of adrenal regulatory input could reduce *NR0B1* expression and compromise cortical development. Altered chromatin boundaries could expose intact *NR0B1* to inappropriate gonadal enhancers during sex determination, delaying *SOX9* activation. Alternatively, insufficient early *NR0B1* activity could impair supporting-cell differentiation. Disruption of *GK* offers a separate explanation for abnormal glycerol metabolism, pending enzyme measurements.

Published human rearrangements produced ectopic contacts upstream of *TASL* in lymphoblastoid cells ([Meinel et al., PMID 36227713](https://pubmed.ncbi.nlm.nih.gov/36227713/)). This establishes architectural plausibility. Whether the relevant enhancer survives the present deletion is a decisive unanswered question.

## Priority computational experiments

**1. Reconstruct each regulatory neighborhood independently.** Resolve segment order, orientation, copy number and junction uncertainty for the human rearrangement, Dax+Long and Dax-short. Map conserved elements, expressed promoters and occupied CTCF sites onto each reconstructed allele. Include *Tasl* and *Tab3* as alternative targets. A conserved SF1-binding element previously required for embryonic gonadal reporter expression showed different adult requirements ([DOI 10.1210/mend.16.4.0802](https://doi.org/10.1210/mend.16.4.0802)). Verify its preservation directly. Reject any specific enhancer-hijacking model whose proposed donor sequence is deleted. Keep independently rearranged cell clones and reporters as separate evidence.

**2. Test developmental specificity.** Use the newly available [GSE288206](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288206) mouse gonadal multiome covering E11.5–E13.5 (Chen et al., 2026). Compare accessibility and expression coupling for deleted versus newly juxtaposed elements across XY supporting progenitors, Sertoli and interstitial cells, with XX and accessibility-matched regions as controls. Prioritize reproducible early XY activity. Wild-type promoter accessibility and missing published contact anchors leave mutant interactions unresolved. Reconcile collection conventions before comparing qPCR with single-cell observations from two mice per genotype. Neither multiplicity-adjusted qPCR result establishes a temporal reversal. Exclude *Sox9*-selected pilot embryos from confirmatory inference.

**3. Exploit Dax-short adult bulk RNA.** Estimate tissue-specific genotype effects on local transcripts, exon usage and junction reads across 23 libraries, accounting for repeated males after identity verification. Compare epididymal duct maturation, testicular germ-cell differentiation and adrenal steroidogenic programs after composition adjustment and degraded-sample exclusion. Use [GSE253852](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253852) for adult mouse adrenal reference states. An epididymal signature surviving segment adjustment would prioritize post-testicular maturation as a motility mechanism. Steroidogenic RNA cannot establish hormone concentrations, and histology currently represents one male per genotype.

## Decisive validation

Prioritize simultaneous promoter-contact profiling and nascent *Nr0b1* transcription in independently staged mutant and control supporting cells and adrenal progenitors. A junction-specific contact gain accompanied by premature transcription favors hijacking. Selective transcription loss with disruption of established regulatory contacts favors enhancer loss. Either mechanism requires independent confirmation in the corresponding human allele.
