# E14 · Which accessible intervals change their neighborhood?

Dax-short **retains all ten** open chromatin regions in the published count table between the outer ends of *Gk* and *Nr0b1*. Five reverse orientation. In the candidate long deletion six are lost, including the major *Gk* promoter. Both *Nr0b1* promoter-proximal intervals survive in both models.

| Count interval on mm10 X (BED coordinates) | Observation in reference supporting cells | Prediction from Dax-short geometry |
| --- | --- | --- |
| 85,827,994–85,828,350 | Consensus peak at E12.5 XY only. Low read support and comparable counts at other ages. | Moves from 364 to 156 kb from *Nr0b1* and from 51 to 257 kb from *Gk*. |
| 86,034,767–86,035,772 | Strongest internal E15.5 XY signal, median 9.08 counts per million assigned counts. Peaks in both sexes. | Moves from 258 to 50 kb from *Gk* and from 156 to 363 kb from *Nr0b1*. |
| 86,075,832–86,076,582 | Just outside both candidate long intervals. Median E11.5 XY signal 7.98 despite no consensus peak at that stage. | Distance to *Nr0b1* unchanged. Validate inherited long junction before classifying. |
| 86,187,121–86,188,204 | Consensus calls in XY at E12.5, E13.5 and E15.5. | Stays 4.1 kb from *Nr0b1*. A useful local control. |

These are predictions for **linear distance**. Five internal elements keep their distance to the canonical *Tasl* start because that start moves with them. These observations do not establish a promoter switch, adult enhancer function, mutant accessibility or a change in physical contacts.

## Sources and checks

We used [GSE277646](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277646) featureCounts and eight normal gonadal consensus BEDs. The reporters for XX and XY differ. Counts were divided by each column sum over 107,899 intervals and scaled by one million. [Table](atac.tsv) entries are medians over three libraries per stage and sex. Consensus means any overlap with the corresponding BED. The separate all-OCR BED has 87,988 rows and six local intervals. Restricting to that BED misses four weak internal intervals. A missing peak call cannot be read as zero accessibility.

Run `python atac.py` and `python bounds.py` in a directory with the original featureCounts .csv.gz (tab separated) and eight consensus .bed.gz files. Python, pandas and NumPy suffice. An independent transform matched all 500,000 positions tested. TSS choices are [M25](../E03/transcript_tss.tsv) *Gk*-201, *Nr0b1*-201 and canonical *Tasl*. Distances are from the lower central base. The long projection is tested at zero, ±5 kb and ±15 kb boundary uncertainty and against a targeted founder junction with two bases of uncertainty. A mixed founder's trace does not establish inheritance.
