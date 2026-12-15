# E23 · Which promoter shares the accessible state?

**The human data support developmental activity near both sides of the rearrangement, but give little evidence for an early XY *NR0B1*-specific target.** In the later gonad the retained 106680 interval shares more barcodes than expected with *NR0B1*. This is also evident in XX tissue. In early XY tissue the same interval shares excess barcodes with *GK*. Neither observation establishes direct regulation.

## Early XY evidence

From [E-MTAB-15028](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-15028), six libraries represent four early XY donors. We counted 10,093 barcode–library pairs with at least five local fragments outside tested features, then computed the expected overlap separately by library and local depth. Accessibility is the median ratio of donor barcode counts to three equal-width nearby windows matched for GC and mappability.

|Human interval corresponding to mouse E14|Accessibility vs matched windows|*NR0B1*, observed / expected|*GK*, observed / expected|*NR0B1* within SOX9 + AMH gate|
|---|---:|---:|---:|---:|
|106675 · lost|1.68×|4 / 6.9|17 / 13.2|3 / 2.1|
|106679 · lost|1.85×|18 / 17.9|37 / 40.1|6 / 5.8|
|106680 · retained|3.33×|24 / 26.6|86 / 65.6|4 / 8.0|
|106682 · retained proximal control|3.44×|56 / 44.6|122 / 101.3|17 / 21.1|

For 106680 and *GK*, observed overlap exceeds the expectation in all four donors. The corrected observed/expected ratio stays at 1.16–1.47 when leaving out each donor, versus 0.95 for pooled nearby controls. At ≥12 background fragments it is 1.42. Within the marker-positive set it falls to 25 observed versus 22.7 expected. The proximal 106682 control shares excess barcodes with *NR0B1*, but nearby matched windows show a similar excess at this stage.

**Marker specificity is limited.** We fetched the three autosomal marker loci separately for all ten early XY and XX libraries. Both *SOX9* and *AMH* promoters were accessible in 1,241 early XY and 628 early XX barcode–library pairs. The double-positive group cannot establish a Sertoli cell identity. Of 118 early XY double-positive barcodes with 106682 accessible, only 17 also showed *NR0B1* accessibility. The same comparison has only four or six coincidences for 106680 or 106679. These sparse observations cannot resolve the target. *TASL* promoter coincidences are especially sparse. *TAB3* gives no consistent alternative signal for the two intervals. The block 08 reporter pair also lacks a matched accessibility excess (0.76× in early XY).

## Development and allele geometry

- In later XY tissue, 106680 coincides with *NR0B1* in 163 barcodes versus 135.4 expected, with an excess in all seven donors. At stricter depth 64 versus 56.4 remain, with six of seven donors positive. Later XX tissue shows 76 versus 45.5 at primary depth. These are different donors at different ages. Cell composition can explain part of the contrast.
- The weaker later XY 106679 association (118 versus 102.4) disappears at stricter depth (39 versus 41.2). The 106682 control is more consistent (171 versus 120.2, then 71 versus 53.7).
- In the long model 106675 and 106679 are lost. In the short model they reverse together. The latter moves from about 258 to 50 kb from *Gk*, while 106675 moves from about 364 to 156 kb from *Nr0b1*. In contrast, 106680 retains its *Nr0b1* distance even though neighboring sequence changes. The four [reciprocal projections](../E18/orthology.tsv) cover 93–99% of their mouse intervals, with gaps. Conserved sequence does not prove conserved targets.

The strongest discriminator is a stage- and cell-matched comparison of contacts and expression for **both *Gk* and *Nr0b1***. A gain of contact from the reversed interval to *Gk* restricted to the short line would suggest a model-specific mechanism. A change involving retained 106680 and *Nr0b1* in the long line would instead implicate altered neighborhood or insulation. Either interpretation needs orthogonal evidence. These counts are cross-sectional accessibility observations in reference tissue.

[Methods](METHODS.md) · [Geometry](geometry.tsv) · [Matched windows](window_qc.tsv) · [Accessibility](matched.tsv) · [Promoter comparisons](promoters.tsv) · [Markers](markers.tsv) · [Within-marker checks](within_marker.tsv)
