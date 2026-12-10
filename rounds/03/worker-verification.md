# Independent verification of the final two experiments

On 10 December 2026, the two original compute-worker sessions supplied independent Python implementations. Both ran on all 44,093 primary observations. The operator checked the native file headers, observation and feature uniqueness, numerical precision and the prespecified minimum-support rule before execution. Both scripts finished successfully.

| Check | What reproduced |
| --- | --- |
| E07 · Recovery of held-out markers | All 16 animal, class and model combinations agreed exactly on the eligible count, correct predictions and abstentions. All nine check genes were absent from both final classifiers. After globin masking, Sertoli recovery was 55.7–65.6%, below the 80% criterion in every mouse. Erythroid recovery was 83.0–92.4%. |
| E08 · Matched Sertoli comparisons | All 24 animal-by-label counts before and after globin filtering agreed. None of the three original label groups had a joint stratum with adequate cells from all four animals. In the high-depth control, the lowest observed globin fractions were 5.13% under the manual and custom Sertoli labels and 7.32% under the manual early Sertoli label. At the prespecified 5% cutoff no cell from that control survived. |

### Reproduction

Run `python independent_check.py PROJECT_ROOT` from the relevant experiment folder with NumPy, pandas and SciPy. Both scripts write aggregate JSON to standard output. Under `PROJECT_ROOT/data/` they expect `observations.tsv`, `raw-var-names.tsv` and the native row-aligned `raw-csr/{data.npy,indices.npy,indptr.npy,shape.json}` of log1p-normalized expression. E07 additionally reads `data/E01_design.tsv`, the two compressed E01 cell-call TSVs, and the two final `selected_features.tsv` tables in `experiments/E01-atlas/{results,no-globin}/`. Only the animal-level summaries and code are public.

[E07 independent check](../../experiments/E07/independent_check.py) · [E08 independent check](../../experiments/E08/independent_check.py)
