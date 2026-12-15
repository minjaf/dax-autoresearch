# Calibration using normal mouse tubule stages

[Tokuoka et al.](https://doi.org/10.1038/s41598-025-06727-x) classified selected, clearly staged, centered mouse tubules on hematoxylin–PAS bright-field sections. Their [STSP repository](https://github.com/funalab/STSP) supplies a public subset of the study's 1,229 RGB photographs. The [E12](../../E12) archives each come from one adult. The comparison asks how much a fixed central clearing measure can vary across normal stages. It assigns no stage to a project photograph.

## Geometry and analysis

A single project scale bar indicates roughly 260 native pixels per 20 µm, giving a nominal field of 327 × 218 µm. At the published reference scale of 0.170635 µm/pixel, the corresponding central crop is 1,914 × 1,276 pixels within a 2,040 × 1,536 image. As in E12, resize to 768 × 512, smooth grayscale values with Gaussian σ = 3.5 pixels and score the fraction at least as bright as the 99th percentile of unsmoothed pixels minus ten grayscale levels. A radius of 128 pixels represents approximately 54 µm under these assumptions.

- Compare the highest and lowest stage medians of this fraction with the E12 contrast of 14.78 percentage points. Repeat at radii of 96 and 160 pixels, and with either the brightness range rescaled or each field's brightest 5% selected. Compare each metric to its own E12 contrast. The stage-extreme comparison intentionally allows an extreme shift in stage representation. It cannot estimate the actual stage mix in the project.
- As a benchmark, draw 22 and 24 pseudo-fields, matching numbers of E12 overlap clusters. For each field draw a stage uniformly, then an image with replacement from that stage. Repeat 10,000 times and summarize the absolute difference between group medians. The two mixtures share a distribution. This is neither an estimate of normal physiological stage frequencies nor a genotype test.
- Use the 237 native-sized images for the primary check. A sensitivity check adds the three 1,360 × 1,024 images after resizing and assumes equal fields of view. Another removes filenames from the archive’s training and validation lists, which overlap its test list. The far periphery is a spatial control. Neither camera exposure nor stains have been harmonized between the two laboratories. Different stage effects across metrics would weaken any claim of equivalence.

## Run

Obtain [datasets.tar.gz](https://github.com/funalab/STSP) from STSP. No trained model is required. With Pillow, NumPy and SciPy run `python ../checks.py` and `python reference.py` from this directory. The script reads labeled TIFFs in memory and checks for duplicated RGB arrays. [Stage summaries](stages.tsv) contain percentages. [Calibration](calibration.tsv) gives spans and simulated contrasts in percentage points.

## Results

In 237 native-sized fields, each stage had 18–20 images. Stage VII had the smallest median (31.43%) and III the largest (54.52%). Both project medians, 27.48% and 12.70%, were lower than every reference stage median. The 23.10-point span in normal material exceeded the project difference of 14.78 points. The direction of this comparison survived all five central metrics, inclusion of smaller images, and removal of the 36 example images. The extreme stages themselves varied with the metric.

In simulations with the same uniform distribution of stages, the median absolute difference was 4.39 points, the 95th percentile 12.71 points, and 236/10,000 draws reached 14.78 points. The corresponding fractions vary across the four alternate central metrics. These are sensitivity benchmarks for a chosen image distribution, without donor-level randomization or comparable acquisition between laboratories.

**Selection check.** The range across 12 medians selects the highest and lowest observed values. To evaluate how much this exaggerates differences, [holdout.py](holdout.py) repeatedly partitions each stage's native images in half, selects the two extreme stages on one half, and measures the same signed difference in the remaining images. Run `python holdout.py` from this directory. In 5,000 splits the median held-out difference was only **5.90 points** (interquartile range −1.91 to 13.34). It retained the same direction in 3,429 splits and reached 14.78 points in 1,032. At the largest central radius the held-out median was essentially zero. These overlapping splits assess image-level stability only. [All six region checks](holdout.tsv).

The selected stage extremes overstate typical held-out differences. Stage composition could contribute, but this reference cannot establish that it accounts for the project observation.
