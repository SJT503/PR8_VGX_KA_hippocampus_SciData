# ==============================================================================
# P2-P5 Axes 4 & 5 Statistical Engine (R 4.5.3: DESeq2 + limma::voomWithQualityWeights)
# Input: geo_submission/processed_files/PR8_VGX_KA_gene_counts_54532x12.tsv (54,532 x 12)
# Outputs:
#   - results/p2_voom_quality_weights_and_carryover.tsv
#   - results/plot_cache/fig3_pca_unadjusted.tsv & results/plot_cache/fig3_pca_cpe_adjusted.tsv
#   - results/p2_pca_variance_explained.tsv
#   - results/p2_deseq2_3comparisons_summary.tsv
#   - results/plot_cache/fig6_volcano_<contrast>.tsv
#   - tables/Supplementary_Table_S1_DEG_full_lists.csv
# ==============================================================================
suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
})

# Run from repository root (see run_all.sh)
dir.create("results/plot_cache", recursive = TRUE, showWarnings = FALSE)
dir.create("tables", recursive = TRUE, showWarnings = FALSE)

cnt_df <- read.delim("geo_submission/processed_files/PR8_VGX_KA_gene_counts_54532x12.tsv",
                     stringsAsFactors = FALSE, check.names = FALSE)
rename_df <- read.delim("data/RENAME_MAP_12libraries.tsv", stringsAsFactors = FALSE)

sample_ids <- rename_df$sample_id
stopifnot(nrow(cnt_df) == 54532, all(sample_ids %in% colnames(cnt_df)))

# Input purity check (mandatory rule)
cnt_mat <- as.matrix(cnt_df[, sample_ids])
storage.mode(cnt_mat) <- "integer"
rownames(cnt_mat) <- cnt_df$gene_id

gene_sym <- ifelse(is.na(cnt_df$gene_name) | cnt_df$gene_name == "" | cnt_df$gene_name == "-",
                   cnt_df$gene_id, cnt_df$gene_name)

snap25_mean <- mean(cnt_mat[gene_sym == "Snap25", ])
oxt_mean <- mean(cnt_mat[gene_sym == "Oxt", ])
ddx3y_mean <- mean(cnt_mat[gene_sym == "Ddx3y", ])
xist_mean <- mean(cnt_mat[gene_sym == "Xist", ])
if (snap25_mean < max(oxt_mean, 1) * 10 || ddx3y_mean < max(xist_mean, 1) * 10) {
  stop("PURITY FAIL in 04_p2_deseq2_and_voom_weights.R!")
}
cat(sprintf("✅ Purity Gate Passed: Snap25=%.0f vs Oxt=%.1f | Ddx3y=%.0f vs Xist=%.1f\n",
            snap25_mean, oxt_mean, ddx3y_mean, xist_mean))

# 1. CPM & Expressed-gene filter (CPM > 1 in >= 3 libraries, matching IL-37 SciData convention)
lib_sizes <- colSums(cnt_mat)
cpm_mat <- sweep(cnt_mat, 2, lib_sizes / 1e6, "/")
keep_expr <- rowSums(cpm_mat > 1.0) >= 3
cat(sprintf("Expressed genes (CPM > 1 in >= 3 libraries): %d / %d\n", sum(keep_expr), nrow(cnt_mat)))

log2cpm_expr <- log2(cpm_mat[keep_expr, ] + 1.0)
sym_expr <- gene_sym[keep_expr]

# 2. Choroid plexus anatomical carryover index (Ttr, Folr1, Prlr, Kl, Sostdc1)
cpe_genes <- c("Ttr", "Folr1", "Prlr", "Kl", "Sostdc1")
cpe_log2cpm <- sapply(cpe_genes, function(g) {
  idx <- which(gene_sym == g)
  log2(colSums(cpm_mat[idx, , drop = FALSE]) + 1.0)
})
cpe_z_mat <- scale(cpe_log2cpm)
cpe_score <- rowMeans(cpe_z_mat)

# 3. limma::voomWithQualityWeights empirical sample quality weights
grp_factor <- factor(rename_df$group, levels = c("Vehicle", "PR8", "PR8_Sham", "PR8_VGX"))
design <- model.matrix(~ 0 + grp_factor)
colnames(design) <- levels(grp_factor)

dge <- DGEList(counts = cnt_mat[keep_expr, ], group = grp_factor)
dge <- calcNormFactors(dge, method = "TMM")
vwqw <- voomWithQualityWeights(dge, design = design, plot = FALSE)
sample_weights <- as.numeric(vwqw$targets$sample.weights)
names(sample_weights) <- sample_ids

qc_weight_df <- data.frame(
  sample_id = sample_ids,
  group = as.character(grp_factor),
  library_size_counts = as.integer(lib_sizes),
  detected_genes_nonzero = as.integer(colSums(cnt_mat > 0)),
  expressed_genes_cpm_gt1 = as.integer(colSums(cpm_mat > 1.0)),
  Ttr_cpm = round(as.numeric(cpm_mat[which(gene_sym == "Ttr")[1], ]), 2),
  Folr1_cpm = round(as.numeric(cpm_mat[which(gene_sym == "Folr1")[1], ]), 2),
  Prlr_cpm = round(as.numeric(cpm_mat[which(gene_sym == "Prlr")[1], ]), 2),
  Kl_cpm = round(as.numeric(cpm_mat[which(gene_sym == "Kl")[1], ]), 2),
  Sostdc1_cpm = round(as.numeric(cpm_mat[which(gene_sym == "Sostdc1")[1], ]), 2),
  choroid_plexus_z_score = round(as.numeric(cpe_score), 4),
  voom_quality_weight = round(sample_weights, 4),
  stringsAsFactors = FALSE
)
write.table(qc_weight_df, "results/p2_voom_quality_weights_and_carryover.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("=== Sample Choroid Plexus Carryover & voomWithQualityWeights ===\n")
print(qc_weight_df[, c("sample_id", "group", "Ttr_cpm", "choroid_plexus_z_score", "voom_quality_weight")])

# 4. Unadjusted PCA vs Choroid-Plexus-Covariate-Adjusted PCA
pca_raw <- prcomp(t(log2cpm_expr), center = TRUE, scale. = FALSE)
var_raw <- (pca_raw$sdev^2) / sum(pca_raw$sdev^2) * 100.0

# Regress out continuous choroid_plexus_z_score while preserving group design (limma::removeBatchEffect)
log2cpm_adj <- removeBatchEffect(log2cpm_expr, covariates = matrix(cpe_score, ncol = 1), design = design)
pca_adj <- prcomp(t(log2cpm_adj), center = TRUE, scale. = FALSE)
var_adj <- (pca_adj$sdev^2) / sum(pca_adj$sdev^2) * 100.0

pca_raw_df <- data.frame(
  sample_id = sample_ids,
  group = as.character(grp_factor),
  PC1 = round(pca_raw$x[, 1], 4),
  PC2 = round(pca_raw$x[, 2], 4),
  PC3 = round(pca_raw$x[, 3], 4),
  choroid_plexus_z_score = round(as.numeric(cpe_score), 4),
  voom_quality_weight = round(sample_weights, 4)
)
pca_adj_df <- data.frame(
  sample_id = sample_ids,
  group = as.character(grp_factor),
  PC1 = round(pca_adj$x[, 1], 4),
  PC2 = round(pca_adj$x[, 2], 4),
  PC3 = round(pca_adj$x[, 3], 4),
  choroid_plexus_z_score = round(as.numeric(cpe_score), 4),
  voom_quality_weight = round(sample_weights, 4)
)
pca_var_df <- data.frame(
  mode = c("Unadjusted_log2CPM", "CPE_covariate_adjusted_log2CPM"),
  n_genes = nrow(log2cpm_expr),
  PC1_pct = round(c(var_raw[1], var_adj[1]), 2),
  PC2_pct = round(c(var_raw[2], var_adj[2]), 2),
  PC3_pct = round(c(var_raw[3], var_adj[3]), 2)
)
write.table(pca_raw_df, "results/plot_cache/fig3_pca_unadjusted.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(pca_adj_df, "results/plot_cache/fig3_pca_cpe_adjusted.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(pca_var_df, "results/p2_pca_variance_explained.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
print(pca_var_df)

# Save pairwise Spearman & Pearson correlation matrices (unadjusted & CPE-adjusted)
spearman_raw <- round(cor(log2cpm_expr, method = "spearman"), 5)
pearson_raw  <- round(cor(log2cpm_expr, method = "pearson"), 5)
spearman_adj <- round(cor(log2cpm_adj, method = "spearman"), 5)
write.table(cbind(sample_id = rownames(spearman_raw), as.data.frame(spearman_raw)),
            "results/plot_cache/fig4_spearman_unadjusted.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(cbind(sample_id = rownames(spearman_adj), as.data.frame(spearman_adj)),
            "results/plot_cache/fig4_spearman_cpe_adjusted.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# 5. Standard DESeq2 across the 3 experimental comparisons + provider Novogene parity check
col_data <- data.frame(group = grp_factor, cpe_z = as.numeric(cpe_score), row.names = sample_ids)
dds <- DESeqDataSetFromMatrix(countData = cnt_mat, colData = col_data, design = ~ group)
dds <- DESeq(dds, quiet = TRUE)

# Also fit CPE-covariate-adjusted DESeq2 (~ cpe_z + group) for transparent Technical Validation comparison
dds_cpe <- DESeqDataSetFromMatrix(countData = cnt_mat, colData = col_data, design = ~ cpe_z + group)
dds_cpe <- DESeq(dds_cpe, quiet = TRUE)

contrasts_list <- list(
  PR8_vs_Vehicle      = c("group", "PR8", "Vehicle"),
  PR8_Sham_vs_PR8     = c("group", "PR8_Sham", "PR8"),
  PR8_VGX_vs_PR8_Sham = c("group", "PR8_VGX", "PR8_Sham")
)

deg_summary_rows <- list()
supp_s1_list <- list()

for (cname in names(contrasts_list)) {
  ct <- contrasts_list[[cname]]
  res_u <- as.data.frame(results(dds, contrast = ct))
  res_c <- as.data.frame(results(dds_cpe, contrast = ct))

  res_u$gene_id <- cnt_df$gene_id
  res_u$gene_name <- gene_sym
  res_u$gene_biotype <- cnt_df$gene_biotype
  res_u$comparison <- cname
  res_u$cpe_adj_log2FoldChange <- round(res_c$log2FoldChange, 5)
  res_u$cpe_adj_pvalue <- signif(res_c$pvalue, 5)
  res_u$cpe_adj_padj <- signif(res_c$padj, 5)

  # Standard provider threshold (|log2FC| >= 1 & P <= 0.05) + FDR < 0.05 count
  up_p05   <- sum(!is.na(res_u$pvalue) & res_u$pvalue <= 0.05 & res_u$log2FoldChange >= 1.0)
  dn_p05   <- sum(!is.na(res_u$pvalue) & res_u$pvalue <= 0.05 & res_u$log2FoldChange <= -1.0)
  up_fdr05 <- sum(!is.na(res_u$padj)   & res_u$padj < 0.05    & res_u$log2FoldChange >= 1.0)
  dn_fdr05 <- sum(!is.na(res_u$padj)   & res_u$padj < 0.05    & res_u$log2FoldChange <= -1.0)
  cpe_fdr05 <- sum(!is.na(res_c$padj)  & res_c$padj < 0.05    & abs(res_c$log2FoldChange) >= 0.5)

  deg_summary_rows[[cname]] <- data.frame(
    comparison = cname,
    up_p05_fc2 = up_p05,
    down_p05_fc2 = dn_p05,
    total_p05_fc2 = up_p05 + dn_p05,
    up_fdr05_fc2 = up_fdr05,
    down_fdr05_fc2 = dn_fdr05,
    total_fdr05_fc2 = up_fdr05 + dn_fdr05,
    cpe_adjusted_fdr05_fc1.4 = cpe_fdr05,
    n_nonzero_genes = sum(!is.na(res_u$baseMean) & res_u$baseMean > 0),
    n_wald_tested_genes = sum(!is.na(res_u$pvalue)),
    stringsAsFactors = FALSE
  )

  # Save volcano plot cache for all expressed genes with non-NA pvalue
  volc_df <- res_u[!is.na(res_u$pvalue) & !is.na(res_u$log2FoldChange),
                   c("comparison", "gene_id", "gene_name", "gene_biotype", "baseMean",
                     "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
                     "cpe_adj_log2FoldChange", "cpe_adj_pvalue", "cpe_adj_padj")]
  write.table(volc_df, file.path("results/plot_cache", paste0("fig6_volcano_", cname, ".tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)

  # Keep genes passing nominal, standard FDR, or CPE-adjusted FDR thresholds in Supplementary Table S1.
  # Selected from the full result table (not volc_df) so that CPE-adjusted hits whose unadjusted P value
  # is NA (Cook's-distance outlier flag in the ~ group model) are not silently dropped.
  s1_cols <- c("comparison", "gene_id", "gene_name", "gene_biotype", "baseMean",
               "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
               "cpe_adj_log2FoldChange", "cpe_adj_pvalue", "cpe_adj_padj")
  sel_nom <- !is.na(res_u$pvalue) & res_u$pvalue <= 0.05 & !is.na(res_u$log2FoldChange) & abs(res_u$log2FoldChange) >= 1.0
  sel_fdr <- !is.na(res_u$padj) & res_u$padj < 0.05
  sel_cpe <- !is.na(res_u$cpe_adj_padj) & res_u$cpe_adj_padj < 0.05 & abs(res_u$cpe_adj_log2FoldChange) >= 0.5
  sig_sub <- res_u[sel_nom | sel_fdr | sel_cpe, s1_cols]
  sig_sub <- sig_sub[order(sig_sub$pvalue, sig_sub$cpe_adj_pvalue, na.last = TRUE), ]
  supp_s1_list[[cname]] <- sig_sub
}

deg_sum_df <- do.call(rbind, deg_summary_rows)
write.table(deg_sum_df, "results/p2_deseq2_3comparisons_summary.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("=== Standard DESeq2 3-Comparison Summary ===\n")
print(deg_sum_df)

supp_s1_all <- do.call(rbind, supp_s1_list)
write.csv(supp_s1_all, "tables/Supplementary_Table_S1_DEG_full_lists.csv", row.names = FALSE)
cat(sprintf("✅ Wrote tables/Supplementary_Table_S1_DEG_full_lists.csv (%d rows)\n", nrow(supp_s1_all)))
