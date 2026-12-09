# Rete labels before and after cluster majority voting

The starting custom classifier assigned **31 of 44,093 cells** to a rete class when cells were labeled individually. Cluster-level majority voting retained **zero** of these labels. Eight of the 31 cells had an original manual label containing “unknown.” This establishes sensitivity to the annotation procedure. It does not establish that the 31 cells are bona fide rete cells or that the deletion expands this lineage.

| Mouse | Genotype | Retained cells | Individually called rete | Called rete after voting | Individually called rete and manually unknown |
| --- | --- | ---: | ---: | ---: | ---: |
| 1A5 | Deletion | 16,786 | 8 | 0 | 2 |
| 1B4 | Control | 12,628 | 4 | 0 | 2 |
| 2B6 | Control | 5,591 | 2 | 0 | 0 |
| 2C3 | Deletion | 9,088 | 17 | 0 | 4 |

Every retained cell has the stored predicted-doublet flag set to false. E02 therefore needs a sensitivity test using the continuous doublet score or incompatible marker combinations. A fresh marker-based comparison is in progress. [Reproduce from the annotated H5AD](label_audit.py)
