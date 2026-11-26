# ------------------------------------------------------------
# Approximate-Wald ranked GSEA (mouse Hallmark) per cell type
# Input : Burak's Excel workbook, one sheet per cell type
#         (Seurat FindMarkers output: p_val, avg_log2FC, pct.1, pct.2, p_val_adj)
# Output: results/gsea_hallmark_all_celltypes.csv, results/qc_summary.csv,
#         results/NES_heatmap.png
# ------------------------------------------------------------
library(readxl); library(dplyr); library(tibble); library(purrr)
library(ggplot2); library(msigdbr); library(fgsea)

# ---- 1. SETTINGS (edit these) --------------------------------
xlsx_path <- "path/to/burak_supplementary.xlsx"   # <- change me
out_dir   <- "results"
# Seurat's avg_log2FC is (ident.1 vs ident.2). pct.1 belongs to ident.1.
# If ident.1 = control and ident.2 = HFHS, set flip <- TRUE so that
# positive stat = UP in HFHS. Confirm this with Burak!
flip      <- FALSE
p_floor   <- 1e-300      # avoids Inf when p underflows to 0
min_size  <- 15; max_size <- 500
dir.create(out_dir, showWarnings = FALSE)
set.seed(42)

# ---- 2. Read every sheet that looks like a FindMarkers table --
sheets <- excel_sheets(xlsx_path)

read_one <- function(sh) {
  df <- read_excel(xlsx_path, sheet = sh)
  names(df)[1] <- "gene"                       # column A has no header
  if (!all(c("p_val", "avg_log2FC") %in% names(df))) return(NULL)
  df
}
dat <- set_names(map(sheets, read_one), sheets) |> compact()
cat("Sheets used:\n"); print(names(dat))

# ---- 3. Approximate Wald stat from two-sided p-value ----------
# DESeq2 Wald p = 2*(1 - pnorm(|z|))  ->  |z| = qnorm(p/2, lower.tail = FALSE)
# Sign comes from avg_log2FC.
make_ranks <- function(df) {
  df <- df |>
    filter(!is.na(gene), !is.na(p_val), !is.na(avg_log2FC)) |>
    mutate(stat = sign(avg_log2FC) * qnorm(pmax(p_val, p_floor) / 2, lower.tail = FALSE))
  if (flip) df$stat <- -df$stat
  df
}
ranked_df <- map(dat, make_ranks)

# ---- 4. QC per sheet (read this before trusting anything) -----
qc <- imap_dfr(ranked_df, function(df, nm) {
  tibble(
    cell_type          = nm,
    n_genes            = nrow(df),
    n_dup_symbols      = sum(duplicated(df$gene)),
    n_at_p_floor       = sum(df$p_val <= p_floor),
    n_padj_lt_0.05     = sum(df$p_val_adj < 0.05, na.rm = TRUE),
    min_abs_log2FC     = round(min(abs(df$avg_log2FC)), 3),
    spearman_stat_vs_lfc = round(cor(df$stat, df$avg_log2FC, method = "spearman"), 3)
  )
})
print(qc); write.csv(qc, file.path(out_dir, "qc_summary.csv"), row.names = FALSE)

# One named, sorted vector per cell type (duplicates -> keep largest |stat|)
ranks <- map(ranked_df, function(df) {
  df <- df |> group_by(gene) |> slice_max(abs(stat), n = 1, with_ties = FALSE) |> ungroup()
  v <- df$stat; names(v) <- df$gene
  sort(v, decreasing = TRUE)
})

# ---- 5. Mouse Hallmark gene sets ------------------------------
hall <- tryCatch(
  msigdbr(species = "Mus musculus", db_species = "MM", collection = "MH"),  # msigdbr >= 10
  error = function(e) msigdbr(species = "Mus musculus", category = "H")      # older versions
)
pathways <- split(hall$gene_symbol, hall$gs_name)
cat("Hallmark sets:", length(pathways), "\n")

# ---- 6. Preranked GSEA per cell type --------------------------------
run_gsea <- function(stats) {
  fgsea(pathways = pathways, stats = stats, minSize = min_size, maxSize = max_size) |>
    as_tibble() |>
    mutate(leadingEdge = map_chr(leadingEdge, paste, collapse = ";"),
           pathway = sub("^HALLMARK_", "", pathway)) |>
    arrange(padj)
}
res <- imap_dfr(ranks, ~ run_gsea(.x) |> mutate(cell_type = .y, .before = 1))
write.csv(res, file.path(out_dir, "gsea_hallmark_all_celltypes.csv"), row.names = FALSE)

cat("\nSignificant pathways (padj < 0.05) per cell type:\n")
print(res |> filter(padj < 0.05) |> count(cell_type))

# ---- 7. Quick overview plot: NES heatmap (* = padj < 0.05) ----------
p <- ggplot(res, aes(cell_type, reorder(pathway, NES, FUN = mean), fill = NES)) +
  geom_tile(color = "white") +
  geom_text(data = filter(res, padj < 0.05), label = "*", size = 5) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) +
  labs(x = NULL, y = NULL, fill = "NES",
       title = "Hallmark GSEA, approx. Wald-ranked (pseudobulk)") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out_dir, "NES_heatmap.png"), p, width = 9, height = 9, dpi = 300)
