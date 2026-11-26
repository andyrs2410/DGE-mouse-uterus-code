# ------------------------------------------------------------
# BH-adjusted DEGs + volcano plots, per cell type
# Run AFTER wald_gsea.R in the same R session (needs ranked_df, flip, out_dir).
# ------------------------------------------------------------
# install.packages(c("ggrepel", "writexl"))   # once
library(ggrepel); library(writexl)
library(dplyr); library(purrr); library(ggplot2)

fdr_cut <- 0.05   # FDR threshold
lfc_cut <- 0      # 0 = FDR only (exploratory list). Set e.g. 0.5 to add a fold-change cutoff

# ---- 1. Recalculate adjusted p with Benjamini-Hochberg --------
# BH is applied to the raw p_val within each cell type (same scope the Bonferroni used).
deg <- map(ranked_df, function(df) {
  df |>
    mutate(padj_BH = p.adjust(p_val, method = "BH"),
           lfc     = if (flip) -avg_log2FC else avg_log2FC,   # same direction rule as the GSEA
           status  = case_when(padj_BH < fdr_cut & lfc >  lfc_cut ~ "Up",
                               padj_BH < fdr_cut & lfc < -lfc_cut ~ "Down",
                               TRUE ~ "NS"))
})

# How many DEGs does BH give vs. Bonferroni?
deg_counts <- imap_dfr(deg, ~ tibble(cell_type = .y,
                                     n_bonferroni = sum(.x$p_val_adj < 0.05, na.rm = TRUE),
                                     n_BH         = sum(.x$padj_BH   < fdr_cut),
                                     up           = sum(.x$status == "Up"),
                                     down         = sum(.x$status == "Down")))
print(deg_counts)
write.csv(deg_counts, file.path(out_dir, "deg_counts_BH_vs_bonferroni.csv"), row.names = FALSE)

# ---- 2. Export gene lists (one sheet per cell type) -----------
write_xlsx(map(deg, ~ arrange(.x, padj_BH)),
           file.path(out_dir, "DEGs_BH_all_genes.xlsx"))
write_xlsx(map(deg, ~ filter(.x, status != "NS") |> arrange(padj_BH)),
           file.path(out_dir, "DEGs_BH_FDR_sig_only.xlsx"))

# ---- 3. Volcano plot function ---------------------------------
volcano <- function(df, title, n_label = 10) {
  df  <- df |> mutate(neglogp = -log10(pmax(padj_BH, 1e-300)))
  lab <- df |> filter(status != "NS") |> slice_max(neglogp, n = n_label, with_ties = FALSE)
  ggplot(df, aes(lfc, neglogp, color = status)) +
    geom_point(size = 0.8, alpha = 0.6) +
    geom_hline(yintercept = -log10(fdr_cut), linetype = "dashed", color = "grey40") +
    geom_text_repel(data = lab, aes(label = gene), size = 3,
                    max.overlaps = Inf, show.legend = FALSE) +
    scale_color_manual(values = c(Up = "#b2182b", Down = "#2166ac", NS = "grey75")) +
    # edit the label once direction is confirmed (e.g. "HFHS vs control")
    labs(title = title, x = "log2 fold change", y = "-log10 (BH-adjusted p)", color = NULL) +
    theme_classic(base_size = 11)
}

# One PNG per cell type
iwalk(deg, function(df, nm) {
  fn <- paste0("volcano_", gsub("[^A-Za-z0-9]+", "_", nm), ".png")
  ggsave(file.path(out_dir, fn), volcano(df, nm), width = 5, height = 4.5, dpi = 300)
})

# One overview figure with all cell types (no labels)
all_df <- bind_rows(deg, .id = "cell_type") |>
  mutate(neglogp = -log10(pmax(padj_BH, 1e-300)))
p_all <- ggplot(all_df, aes(lfc, neglogp, color = status)) +
  geom_point(size = 0.4, alpha = 0.5) +
  geom_hline(yintercept = -log10(fdr_cut), linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c(Up = "#b2182b", Down = "#2166ac", NS = "grey75")) +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 4) +
  labs(x = "log2 fold change", y = "-log10 (BH-adjusted p)", color = NULL) +
  theme_classic(base_size = 9)
ggsave(file.path(out_dir, "volcano_all_celltypes.png"), p_all, width = 12, height = 9, dpi = 300)
