# E18 · Human developmental chromatin at the locus

**Two mouse intervals point to a useful human comparison.** The human counterpart of 106679 is lost. Its neighbor 106680 remains near the join. Both show higher accessibility than both adjacent windows in seven of eight early fetal gonad donors. The strongest reporter pair in block 08 clears the same comparison in zero of eight. These observations prioritize the lost and retained elements for separate tests of regulatory activity and physical contacts.

## What the structural evidence supports

Early clinical notation and later junction evidence yield the same coding interpretation in three curated reference transcripts. The *NR0B1* gene is intact. *TASL* is lost, and the rearrangement removes the 5′ portion of *GK*. This gives a direct candidate for glycerol metabolism and leaves *NR0B1* dosage in developing tissues unresolved. All tested interpretations also remove 13 [ENCODE CTCF clusters](ctcf.tsv), five present in at least 100 source tracks. This motivates a boundary hypothesis. It does not identify the relevant fetal insulator.

## Human gonads

We extracted chrX fragments from the mixed tissue libraries of [E-MTAB-15028](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-15028). The early analysis includes all ten CS17–22 libraries, four XY and four XX independent donors after combining two pairs of libraries. Each fold change below compares fragments in a window with the average of its two equal-width flanks in the same donor. Insertion counts give the same numbers of early donors above both flanks. Sex groups differ in developmental stage, tissue composition and X dosage. A sex-specific effect is not established.

|Candidate|Aligned mouse bases, reciprocal|Status|Early XY median fold|Early XX median fold|Above both flanks, XY / XX|
|---|---:|---|---:|---:|---|
|106675|347/356|Lost|1.31|1.20|3/4 · 2/4|
|106679|993/1,005|Lost|1.75|1.83|3/4 · 4/4|
|106680|701/750|Retained|1.66|1.86|3/4 · 4/4|
|Block 08, paired 250 bp windows|Human reporter|Retained|0.65|0.41|0/4 · 0/4|

The full retrieval covers 997,098 local fragment records across 26 libraries from 24 independent donors. In a separate later group (10–21 weeks), **all 16 donors** have higher counts than both adjacent windows at each of 106679 and 106680. None has a higher count than both neighbors at the block 08 reporter pair. Later XY donors have median fold changes of 3.97 and 2.78 at the two projected elements, compared with 1.82 and 1.72 in later XX donors. The age distributions differ.

The aligned core of 106680 and its overlapping distal enhancer-like registry entry EH38E2748244 remain outside all tested loss masks. A 100 bp profile shows concentrated insertion signal on the retained side. Deletion could still change this element's neighbors. In [E14](../E14/README.md) the corresponding mouse interval also lies outside the inferred long deletion. The aligned bases of 106679 have no matching entry in the queried cCRE registry. Its fetal gonad signal warrants attention despite this gap.

## Adrenal and hepatic comparison

In [HDMA](https://doi.org/10.1038/s41586-026-10326-9) all four reference fetal adrenal cortex clusters have promoter accessibility and 9–10 predicted activity-by-contact (ABC) links to *NR0B1*, all within 26 kb. None of these links derives from the lost interval. The retained 106682 counterpart has an ABC assignment to *NR0B1* in all four, making it a useful positive control. Adrenal peaks overlap 106680 in two clusters and 106679 in one. In that cluster, the latter interval has an assignment to *TASL* (CXorf21).

Three fetal hepatocyte clusters have predicted *NR0B1* links from both the lost region and retained block 08. One cluster has no *NR0B1* link. All four have a *TAB3* assignment in block 08. The hepatic ABC candidate ends 68 bp before the paired reporter windows. It is distinct from their local maximum, although broader hepatic peak intervals overlap the windows. The 106675 counterpart overlaps peaks in all four hepatic clusters and assignments to both *GK* and *NR0B1* in three. None of the seven E13 reporter windows overlaps an adrenal *NR0B1* ABC assignment. Block 11 offset 250 is accessible in early human gonads and assigned to *TAB3* in all four adrenal clusters.

**Implication.** A direct loss of a dominant reference adrenal enhancer for *NR0B1* has limited support in these tracks. Test whether a retained element changes contacts after rearrangement, alongside loss of developmental activity at 106679. Agreement of *NR0B1* changes and element-specific contacts across matched supporting cells would strengthen that model. A change restricted to *GK* or *TASL* would redirect the interpretation. The current data are WT tissue and model predictions. They do not demonstrate mutant contacts, patient expression or Sertoli-specific accessibility.

[Methods and inputs](README.md) · [Reference mappings](orthology.tsv) · [Registry](annotations.tsv) · [Fetal donor summaries](gonad_summary.tsv) · [Flank controls](flanks.tsv) · [HDMA links](atlas.tsv) · [Ortholog context](ortholog_contexts.tsv) · [Reporter context](reporter_overlap.tsv)
