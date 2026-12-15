# E12 · Adult Dax-short testis histology

**Central pale regions occupied less of the photographed area in the inversion archive.** These are selected images of one adult per genotype. A pale area can reflect luminal space, sperm and other contents, stage, section angle, processing or field placement. The measurements cannot establish lumen narrowing, obstruction or a genotype effect.

| Median percentage of region scored pale | Control | Inversion |
|---|---:|---:|
| Central disk, all 31 and 35 fields | 28.40 | 15.53 |
| Central disk, tubule-centered overlap clusters | 27.48 | 12.70 |
| Far periphery, same clusters | 8.37 | 8.06 |
| Central disk, also merging possible serial views | 26.53 | 13.86 |
| Central disk, brightness rescaled | 27.86 | 14.67 |
| Central disk, brightest 5% of each field | 15.45 | 5.89 |
| Outer annulus, same 5% cutoff | 1.41 | 1.78 |

**Sampling.** All 66 native RGB arrays were unique. Normalized cross-correlation of high-pass images found 19 translated pairs sharing at least 15% of the frame, including six sharing at least 35%. One pair shared 88%. Review of shuffled contact sheets flagged one vessel-centered and one ambiguous thin-walled profile. The other 30 and 34 images formed 22 and 24 overlap clusters. Each cluster contributed its median. Clusters are neither biological replicates nor guaranteed unique tubules. No field-level significance tests were used.

**Image check.** The central disk was 128 pixels in radius after resizing to 768 × 512. The primary threshold was ten grayscale units below each field's 99th percentile, applied after smoothing. All nine radius and cutoff combinations gave the same ordering. It persisted with 48-pixel offsets and after excluding fields with extensive peripheral clearing. Only one visible scale bar was confirmed. Absolute diameters and formal stage frequencies were not estimated.

**Source check.** Both archives show elongated material directed into the lumen. All four collaborator-deck images on slides 18–19 match archived fields. Both unlabeled slide 19 images are inversion fields. One contains the large dark profile flagged on notebook slide 125. Its identity remains uncertain. Prior comments about sparse contents in some lumina address a different feature from central pale area. The embryonic staining record reports differing SOX9 exposures and uncertain NR0B1 specificity in sections.

**Biological follow-up.** Score randomly sampled, [stage-matched](https://pubmed.ncbi.nlm.nih.gov/19685330/) near-transverse profiles in independent animals. Separate luminal area, epithelial height and retained material. Pair these with rete and epididymal histology and sperm function across epididymal segments. Loss of the central difference after matching would weaken a primary tubule explanation.

**Reproduction.** With Python, Pillow, NumPy and SciPy, run `python fields.py manifest.json private_output`, then `python independent_check.py private_output/private_check.npz`. The private JSON manifest lists pairs of relative TIFF path and label (0 control, 1 inversion). The review flags use zero-based ranks of file SHA-256 digests for the original 66 files. New or re-encoded collections require a fresh review. Keep all inputs and working outputs private.
