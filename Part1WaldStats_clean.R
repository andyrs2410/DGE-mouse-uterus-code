# ==============================================================
# Pseudobulk ranked GSEA (approx. Wald) + BH DEGs + volcano + NES heatmaps
# One script, run top to bottom, ONCE PER WORKBOOK.
#
# Before each run: edit the 3 settings in section 0 (xlsx_path, out_dir, flip),
# then Session > Restart R so nothing from the previous workbook lingers.
#
# Outputs (in out_dir):
#   qc_summary.csv                      QC incl. skew check (median_stat, frac_positive)
#   gsea_hallmark_all_celltypes.csv     GSEA, raw ranks
#   gsea_hallmark_centered.csv          GSEA, median-centered ranks (sensitivity)
#   gsea_raw_vs_centered.csv            how much centering changed things
#   NES_heatmap_all.png / _top10.png               (raw)
#   NES_heatmap_all_centered.png / _top10_centered.png
#   deg_counts_BH_vs_bonferroni.csv
#   DEGs_BH_all_genes.xlsx / DEGs_BH_FDR_sig_only.xlsx
#   volcano_<cell_type>.png, volcano_all_celltypes.png
# ==============================================================

# ---- 0. SETTINGS (the only part you edit) ----------------------
# One-time installs (run in the console, not every time):
# install.packages(c("readxl","dplyr","tibble","purrr","ggplot2","msigdbr","ggrepel","writexl"))
# BiocManager::install("fgsea")

setwd("/Users/andyrosas/Labwork")
xlsx_path <- "DEseqcomparisonsubset.xlsx"     # workbook: all cell types, OR the stromal one

out_dir   <- "results_subsetcells"       # use a DIFFERENT folder per workbook, e.g. "results_stroma"

# Seurat's avg_log2FC is (ident.1 vs ident.2). If ident.1 = control, set TRUE so
# positive = UP in HFHS. UNCONFIRMED: check with Burak before interpreting direction.
flip       <- FALSE

fdr_cut    <- 0.05    # FDR threshold for DEG calls / heatmap stars
lfc_cut    <- 0       # 0 = FDR only (exploratory). e.g. 0.5 adds a fold-change cutoff
center_lfc <- TRUE    # volcano: subtract each cell type's median log2FC (fixes tilt)
p_floor    <- 1e-300  # avoids Inf when p underflows to 0
min_size   <- 15; max_size <- 500   # Hallmark gene-set size limits for GSEA

library(readxl); library(dplyr); library(tibble); library(purrr)
library(ggplot2); library(msigdbr); library(fgsea)

library(ggrepel); library(writexl)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

set.seed(42)

# ---- 1. Read every sheet that looks like a FindMarkers table ---

sheets <- excel_sheets(xlsx_path)

read_one <- function(sh) {
  df <- read_excel(xlsx_path, sheet = sh)
  names(df)[1] <- "gene"                          # column A has no header
  if (!all(c("p_val", "avg_log2FC") %in% names(df))) return(NULL)
  df
}
dat <- set_names(map(sheets, read_one), sheets) |> compact()
cat("Sheets used:\n"); print(names(dat))

# ---- 2. Approximate Wald stat from the two-sided p-value --------
# DESeq2 Wald p = 2*(1 - pnorm(|z|))  ->  |z| = qnorm(p/2, lower.tail = FALSE); sign from log2FC.
make_ranks <- function(df) {
  df <- df |>
    filter(!is.na(gene), !is.na(p_val), !is.na(avg_log2FC)) |>
    mutate(stat = sign(avg_log2FC) * qnorm(pmax(p_val, p_floor) / 2, lower.tail = FALSE))
  if (flip) df$stat <- -df$stat
  df
}
ranked_df <- map(dat, make_ranks)

# ---- 3. QC (read this before trusting anything) -----------------
# Healthy: n_genes ~13-22k, n_at_p_floor ~0, frac_positive near 0.5, median_stat near 0.

qc <- imap_dfr(ranked_df, function(df, nm) {
  tibble(cell_type            = nm,
         n_genes              = nrow(df),
         n_dup_symbols        = sum(duplicated(df$gene)),
         n_at_p_floor         = sum(df$p_val <= p_floor),
         n_padj_lt_0.05       = sum(df$p_val_adj < 0.05, na.rm = TRUE),
         min_abs_log2FC       = round(min(abs(df$avg_log2FC)), 3),
         spearman_stat_vs_lfc = round(cor(df$stat, df$avg_log2FC, method = "spearman"), 3),
         median_stat          = round(median(df$stat), 3),
         frac_positive        = round(mean(df$stat > 0), 3),
         sd_stat              = round(sd(df$stat), 3))
})
print(qc)
write.csv(qc, file.path(out_dir, "qc_summary.csv"), row.names = FALSE)

# ---- 4. Ranked gene vectors (raw and median-centered) -----------
# One named, sorted vector per cell type (duplicate symbols -> keep largest |stat|)
ranks <- map(ranked_df, function(df) {
  df <- df |> group_by(gene) |> slice_max(abs(stat), n = 1, with_ties = FALSE) |> ungroup()
  v <- df$stat; names(v) <- df$gene
  sort(v, decreasing = TRUE)
})
ranks_c <- map(ranks, ~ .x - median(.x))   # centering keeps gene ORDER; only changes weights

# ---- 5. Mouse Hallmark gene sets --------------------------------
hall <- tryCatch(
  msigdbr(species = "Mus musculus", db_species = "MM", collection = "MH"),  # msigdbr >= 10
  error = function(e) msigdbr(species = "Mus musculus", category = "H")      # older versions
)
pathways <- split(hall$gene_symbol, hall$gs_name)
cat("Hallmark sets:", length(pathways), "\n")

# ---- 6. Preranked GSEA: raw and centered ------------------------
run_gsea <- function(stats) {
  fgsea(pathways = pathways, stats = stats, minSize = min_size, maxSize = max_size) |>
    as_tibble() |>
    mutate(leadingEdge = map_chr(leadingEdge, paste, collapse = ";"),
           pathway = sub("^HALLMARK_", "", pathway)) |>
    arrange(padj)
}
res   <- imap_dfr(ranks,   ~ run_gsea(.x) |> mutate(cell_type = .y, .before = 1))
res_c <- imap_dfr(ranks_c, ~ run_gsea(.x) |> mutate(cell_type = .y, .before = 1))
write.csv(res,   file.path(out_dir, "gsea_hallmark_all_celltypes.csv"), row.names = FALSE)
write.csv(res_c, file.path(out_dir, "gsea_hallmark_centered.csv"),      row.names = FALSE)

cat("\nSignificant pathways (padj < ", fdr_cut, ") per cell type, raw:\n", sep = "")
print(res |> filter(padj < fdr_cut) |> count(cell_type))

# How much does centering change things? (NA-safe)
cmp <- res |> select(cell_type, pathway, NES_raw = NES, padj_raw = padj) |>
  inner_join(res_c |> select(cell_type, pathway, NES_ctr = NES, padj_ctr = padj),
             by = c("cell_type", "pathway"))
cmp_summary <- cmp |> group_by(cell_type) |>
  summarise(nes_cor    = round(cor(NES_raw, NES_ctr, method = "spearman", use = "complete.obs"), 2),
            sig_raw    = sum(padj_raw < fdr_cut, na.rm = TRUE),
            sig_ctr    = sum(padj_ctr < fdr_cut, na.rm = TRUE),
            sign_flips = sum(sign(NES_raw) != sign(NES_ctr), na.rm = TRUE))
print(cmp_summary)
write.csv(cmp_summary, file.path(out_dir, "gsea_raw_vs_centered.csv"), row.names = FALSE)

# ---- 7. NES heatmaps: all pathways and top 10 -------------------
# Pathways ordered by number of cell types significant (ties: larger mean |NES|).
plot_nes_heatmap <- function(res, top_n = NULL, file, sig_cut = fdr_cut,
                             title = "Hallmark GSEA, approx. Wald-ranked (pseudobulk)") {
  pathway_rank <- res |>
    group_by(pathway) |>
    summarise(n_sig = sum(padj < sig_cut, na.rm = TRUE),
              mean_abs_nes = mean(abs(NES), na.rm = TRUE), .groups = "drop") |>
    arrange(desc(n_sig), desc(mean_abs_nes))
  keep <- if (is.null(top_n)) pathway_rank$pathway else head(pathway_rank$pathway, top_n)

  d <- res |>
    filter(pathway %in% keep) |>
    mutate(pathway   = factor(pathway, levels = rev(keep)),   # rank 1 plotted at the TOP
           cell_type = sub(" DEGs$", "", cell_type))

  p <- ggplot(d, aes(cell_type, pathway, fill = NES)) +
    geom_tile(color = "white") +
    geom_text(data = filter(d, padj < sig_cut), label = "*", size = 5) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) +
    labs(x = NULL, y = NULL, fill = "NES", title = title,
         caption = paste0("* padj < ", sig_cut, ". Pathways ordered by number of cell types significant",
                          if (!is.null(top_n)) paste0(" (top ", top_n, ")") else "", ".")) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  ggsave(file, p, width = 9,
         height = if (is.null(top_n)) 9 else max(4, 0.35 * length(keep) + 2.5), dpi = 300)
  invisible(p)
}


plot_nes_heatmap(res,   top_n = NULL, file = file.path(out_dir, "NES_heatmap_all.png"))
plot_nes_heatmap(res,   top_n = 10,   file = file.path(out_dir, "NES_heatmap_top10.png"))
plot_nes_heatmap(res_c, top_n = NULL, file = file.path(out_dir, "NES_heatmap_all_centered.png"),
                 title = "Hallmark GSEA, approx. Wald-ranked, median-centered")
plot_nes_heatmap(res_c, top_n = 10,   file = file.path(out_dir, "NES_heatmap_top10_centered.png"),
                 title = "Hallmark GSEA, approx. Wald-ranked, median-centered")

# ---- 8. BH-adjusted DEGs + volcano plots ------------------------
# BH uses the raw p_val, so FDR calls are NOT changed by centering. Centering only
# shifts the fold change used for the x-axis and the Up/Down label.
xlab_lfc <- if (center_lfc) "log2 fold change (median-centered)" else "log2 fold change"

deg <- map(ranked_df, function(df) {
  lfc_raw <- if (flip) -df$avg_log2FC else df$avg_log2FC     # same direction rule as GSEA
  shift   <- if (center_lfc) median(lfc_raw) else 0
  df |>
    mutate(padj_BH       = p.adjust(p_val, method = "BH"),
           lfc_raw       = lfc_raw,
           lfc           = lfc_raw - shift,
           stat_centered = stat - median(stat),
           status        = case_when(padj_BH < fdr_cut & lfc >  lfc_cut ~ "Up",
                                     padj_BH < fdr_cut & lfc < -lfc_cut ~ "Down",
                                     TRUE ~ "NS"))
})

deg_counts <- imap_dfr(deg, ~ tibble(cell_type          = .y,
                                     median_lfc_removed = round(median(.x$lfc_raw) * center_lfc, 3),
                                     n_bonferroni       = sum(.x$p_val_adj < 0.05, na.rm = TRUE),
                                     n_BH               = sum(.x$padj_BH < fdr_cut),
                                     up                 = sum(.x$status == "Up"),
                                     down               = sum(.x$status == "Down")))
print(deg_counts)

write.csv(deg_counts, file.path(out_dir, "deg_counts_BH_vs_bonferroni.csv"), row.names = FALSE)

write_xlsx(map(deg, ~ arrange(.x, padj_BH)),
           file.path(out_dir, "DEGs_BH_all_genes.xlsx"))
write_xlsx(map(deg, ~ filter(.x, status != "NS") |> arrange(padj_BH)),
           file.path(out_dir, "DEGs_BH_FDR_sig_only.xlsx"))

volcano <- function(df, title, n_label = 10) {
  df  <- df |> mutate(neglogp = -log10(pmax(padj_BH, 1e-300)))
  lab <- df |> filter(status != "NS") |> slice_max(neglogp, n = n_label, with_ties = FALSE)
  ggplot(df, aes(lfc, neglogp, color = status)) +
    geom_point(size = 0.8, alpha = 0.6) +
    geom_hline(yintercept = -log10(fdr_cut), linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = 0, linetype = "dotted", color = "grey60") +
    geom_text_repel(data = lab, aes(label = gene), size = 3,
                    max.overlaps = Inf, show.legend = FALSE) +
    scale_color_manual(values = c(Up = "#b2182b", Down = "#2166ac", NS = "grey75")) +
    # once direction is confirmed, make the label e.g. "HFHS vs control"
    labs(title = title, x = xlab_lfc, y = "-log10 (BH-adjusted p)", color = NULL) +
    theme_classic(base_size = 11)
}

# One PNG per cell type
iwalk(deg, function(df, nm) {
  fn <- paste0("volcano_", gsub("[^A-Za-z0-9]+", "_", nm), ".png")
  ggsave(file.path(out_dir, fn), volcano(df, nm), width = 5, height = 4.5, dpi = 300)
})

# One overview figure with all cell types (grid size adapts: 13 sheets or 5)
n_col <- ceiling(sqrt(length(deg))); n_row <- ceiling(length(deg) / n_col)
all_df <- bind_rows(deg, .id = "cell_type") |>
  mutate(neglogp = -log10(pmax(padj_BH, 1e-300)))
p_all <- ggplot(all_df, aes(lfc, neglogp, color = status)) +
  geom_point(size = 0.4, alpha = 0.5) +
  geom_hline(yintercept = -log10(fdr_cut), linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey60") +
  scale_color_manual(values = c(Up = "#b2182b", Down = "#2166ac", NS = "grey75")) +
  facet_wrap(~ cell_type, scales = "free_y", ncol = n_col) +
  labs(x = xlab_lfc, y = "-log10 (BH-adjusted p)", color = NULL) +
  theme_classic(base_size = 9)
ggsave(file.path(out_dir, "volcano_all_celltypes.png"), p_all,
       width = 3 * n_col, height = 2.8 * n_row + 0.5, dpi = 300)

cat("\nDone. Outputs in:", normalizePath(out_dir), "\n")
