# Revision scripts, December 2026

Run in this order from `analysis/scripts/revision`. Nothing in the original pipeline was changed.

| Script | What it does | Needs |
|---|---|---|
| `rev1_pseudobulk_counts.py 01 03 05 06 07b 08` | Sums raw counts per section, sample or field of view | h5py, scipy |
| `rev2_07b_corrected_contrast.py <GSE275026_RAW.tar> <out.csv>` | Cell-level test for 07b with the genotypes in GEO | statsmodels |
| `rev3_sample_level_de.R <results folder> <out.csv>` | Differential expression per animal | R, edgeR |
| `rev4_enrichment_checks.py <master_DE_table.csv> <gmt folder> <results folder>` | Every enrichment number in the paper | scipy |
| `rev5_figure.py <results folder> <out.png>` | Fig. 1 | matplotlib |
| `rev6_clusterprofiler.R <lists.csv> <t2g.csv> <out.csv>` | Same lists through clusterProfiler itself | R, clusterProfiler |

Results folder: `analysis/results/revision_2026-12`. Random seeds are set in the scripts.

Dataset 07b: the file labels FADPU and FADTV are not genotypes. GEO (GSE275026) lists
635 and 663 as control, 348, 538 and 662 as 5xFAD, 521 and 668 as 5xFAD;PU.1-low and 411 as
5xFAD;PU.1-high. `master_DE_table.csv` still holds the old 07b comparison; `rev4` swaps in the corrected list.
