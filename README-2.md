# Mouse-level pathway analysis of pseudobulk scRNA-seq results (ranked GSEA)

Supporting analysis for a manuscript comparing HFHS and control mice (5 mice per group). It re-analyses pseudobulk differential expression results to ask whether pathway-level conclusions hold when **individual mice, not individual cells, are treated as the unit of replication**.

> **Status: preliminary.** Results use an approximation of the Wald statistic (see [Limitations](#limitations)) and will be updated once native DESeq2 output is available.

## Background

Reviewers criticised the original single-cell analysis (DESeq2/MAST on single cells) for effectively treating each cell as an independent sample, which inflates significance. The mouse-level pseudobulk DESeq2 analysis finds few genes at an adjusted p-value cutoff, so a DEG-list enrichment is not workable. The pathway tool used downstream (SCPA) is also cell-based.

This repository implements a sample-aware alternative:

1. Rank **all detected genes** per cell type by a Wald-type statistic (log2FC / SE), which keeps the direction and strength of change and does not need a significance cutoff.
2. Run **preranked GSEA** on the mouse Hallmark gene sets.
3. Compare the enriched pathways with the SCPA results. If similar, this is supplementary; if different, it replaces the SCPA analysis in the main figure.

It also recalculates adjusted p-values with Benjamini-Hochberg (BH) and makes volcano plots for an exploratory FDR < 0.05 DEG list.

## Input data

Excel workbooks with one sheet per cell type, in Seurat `FindMarkers` format (first column = gene symbol):

| column | meaning |
|---|---|
| `p_val` | raw p-value |
| `avg_log2FC` | log2 fold change (ident.1 vs ident.2) |
| `pct.1`, `pct.2` | fraction of samples detecting the gene in each group |
| `p_val_adj` | Bonferroni-adjusted p-value (Seurat default) |

Two workbooks are used: all cell types (13 sheets) and the stromal subclusters (5 sheets). **The data are not included in this repository** (unpublished). Place them in `data/` and edit the paths in the scripts.

## Scripts

| script | what it does |
|---|---|
| `wald_gsea.R` | Reads the workbook, computes the approximate Wald statistic, runs QC, runs preranked GSEA (fgsea) on mouse Hallmark sets, writes results tables. |
| `volcano_BH.R` | Recalculates BH-adjusted p-values, exports DEG lists (all genes / FDR < 0.05), makes one volcano plot per cell type and a combined overview. Run after `wald_gsea.R` in the same R session. |
| `heatmap_top10.R` | NES heatmaps (all pathways, and top 10) ordered by number of cell types in which each pathway is significant. Run after `wald_gsea.R`. |

## Methods

- **Approximate Wald statistic.** `stat = sign(avg_log2FC) * qnorm(p_val / 2, lower.tail = FALSE)`. This equals log2FC / SE if the p-values come from DESeq2's Wald test (normal approximation). p-values are floored at 1e-300 to avoid infinite values. Excel equivalent: `=-SIGN(C2)*NORM.S.INV(B2/2)`.
- **Gene ranking.** All genes with a valid p-value and fold change are ranked by `stat`; duplicate symbols keep the largest |stat|.
- **GSEA.** `fgsea` (preranked), mouse Hallmark sets from `msigdbr` (MSigDB `MH`), gene-set size 15-500, `set.seed(42)`. Output per pathway: ES, NES, p-value, BH-adjusted p-value, leading-edge genes.
- **BH correction.** `p.adjust(p_val, method = "BH")`, applied per cell type to the raw p-values.
- **Direction.** Set `flip <- TRUE` in `wald_gsea.R` if ident.1 is the control group so that positive values mean "up in HFHS".

## How to run

R 4.5.2. Install once:

```r
install.packages(c("readxl", "dplyr", "tibble", "purrr", "ggplot2", "msigdbr",
                   "ggrepel", "writexl"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("fgsea")
```

For each workbook, in one R session:

1. In `wald_gsea.R`, set `xlsx_path`, a separate `out_dir` per workbook (e.g. `results_all_celltypes`, `results_stroma`) and `flip`.
2. `source("wald_gsea.R")`
3. `source("volcano_BH.R")`
4. `source("heatmap_top10.R")`

Do the full sequence for one workbook before loading the next, since each run replaces `ranked_df`.

## Outputs (per `out_dir`)

- `qc_summary.csv`: genes per sheet, duplicates, p-value floor hits, DEGs at adj. p < 0.05, correlation of stat vs log2FC
- `gsea_hallmark_all_celltypes.csv`: GSEA results, all pathways and cell types
- `deg_counts_BH_vs_bonferroni.csv`, `DEGs_BH_all_genes.xlsx`, `DEGs_BH_FDR_sig_only.xlsx`
- `volcano_<cell_type>.png`, `volcano_all_celltypes.png`
- `NES_heatmap_all.png`, `NES_heatmap_top10.png`

## Limitations

- **Approximate statistic.** The Wald statistic is back-calculated from p-values, not taken from DESeq2's `stat` column, and assumes the p-values are from a DESeq2 Wald test. Replacing it with the native `stat` column is a one-line change in `wald_gsea.R`.
- **Fold-change skew.** In several cell types (macrophage, cDC1, cDC2, ILC-like, Endo1; and Hand2- stroma in the opposite direction) most genes have a fold change of the same sign. The sign of the statistic comes from Seurat's `avg_log2FC`, so this reflects the exported fold changes (likely normalization or composition). Median-centering does not change gene order and therefore barely changes GSEA results. Results for these cell types are provisional.
- **GSEA p-values are not mouse-level.** fgsea permutes genes and ignores gene-gene correlation, so its p-values are anti-conservative. NES, direction and consistency across cell types are the more reliable readouts.
- **BH is recalculated, not native.** DESeq2 also applies independent filtering before BH, so the recalculated FDRs are slightly more conservative than a native run. The DEG lists are exploratory.
- **Direction** (up/down in HFHS) depends on which group was ident.1 in the original analysis.

## To do

- [ ] Confirm `test.use` and ident.1/ident.2 with the original analysis
- [ ] Rerun from the pseudobulk count matrix / native DESeq2 object (real `lfcSE` and `stat`, BH, size-factor normalization)
- [ ] Compare NES with SCPA scores per pathway and cell type
- [ ] Optional: permute mouse labels for mouse-level pathway p-values

## Authors / contact

[Your name, lab, contact]

## License

[Choose a license, or note "All rights reserved" until publication]
