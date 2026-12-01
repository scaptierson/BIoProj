# 1. Подключение библиотек

library(edgeR)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)

dir.create("results/qc_plots", showWarnings = FALSE, recursive = TRUE)
dir.create("results/logs", showWarnings = FALSE, recursive = TRUE)

pal_fibrosis <- c("F0-F2" = "#2B6CB0", "F3-F4" = "#C53030")
pal_genotype <- c("Genotype_1" = "#2F855A", "Genotype_3" = "#D69E2E")


# 2. Загрузка подготовленных данных

prepared_data <- readRDS("data/processed/hcv_data.rds")

count_matrix    <- prepared_data$counts
gene_annotation <- prepared_data$gene_annotation
sample_table    <- prepared_data$sample_table

sample_table$fibrosis_group <- factor(sample_table$fibrosis_group, levels = c("F0-F2", "F3-F4"))
sample_table$sex            <- factor(sample_table$sex)
sample_table$genotype       <- factor(sample_table$genotype, levels = c("Genotype_1", "Genotype_3"))

design_formula <- ~ sex + genotype + fibrosis_group
design_matrix  <- model.matrix(design_formula, data = sample_table)


# 3. Создание объекта DGEList и первичные метрики качества

y <- DGEList(
  counts  = count_matrix,
  samples = sample_table,
  group   = sample_table$fibrosis_group
)

library_size   <- colSums(y$counts)
zero_fraction  <- colMeans(y$counts == 0)
detected_genes <- colSums(y$counts > 0)

qc_metrics <- data.frame(
  Run                   = colnames(y),
  Fibrosis              = sample_table$fibrosis_group,
  Sex                   = sample_table$sex,
  Genotype              = sample_table$genotype,
  Library_Size          = library_size,
  Library_Size_Millions = library_size / 1e6,
  Detected_Genes        = detected_genes,
  Zero_Fraction         = zero_fraction,
  stringsAsFactors      = FALSE
)

cat("\nРазмер библиотек (риды):\n")
print(summary(qc_metrics$Library_Size))

cat("\nДоля нулевых значений:\n")
print(summary(qc_metrics$Zero_Fraction))

qc_metrics_ordered <- qc_metrics[order(qc_metrics$Library_Size_Millions), ]
qc_metrics_ordered$Run <- factor(qc_metrics_ordered$Run, levels = qc_metrics_ordered$Run)

lib_plot <- ggplot(qc_metrics_ordered, aes(x = Run, y = Library_Size_Millions, fill = Fibrosis)) +
  geom_col(width = 0.8, alpha = 0.9) +
  geom_hline(yintercept = median(qc_metrics$Library_Size_Millions), linetype = "dashed", color = "grey30") +
  scale_fill_manual(values = pal_fibrosis) +
  labs(
    title = "Library size distribution across samples",
    x     = "Samples",
    y     = "Library size (millions of reads)",
    fill  = "Fibrosis"
  ) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))

ggsave("results/qc_plots/library_sizes.png", lib_plot, width = 10, height = 5.5, dpi = 300)


# 4. Фильтрация генов и TMM-нормализация

keep_genes <- filterByExpr(y, design = design_matrix)

cat("\nКоличество генов до фильтрации:", nrow(y), "\n")
cat("Количество генов после фильтрации:", sum(keep_genes), "\n")

y <- y[keep_genes, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
qc_metrics$TMM_Norm_Factor <- y$samples$norm.factors

log_cpm <- cpm(y, log = TRUE, prior.count = 2)


# 5. Распределение экспрессии (Boxplot и Density)

log_cpm_long <- stack(as.data.frame(log_cpm))
colnames(log_cpm_long) <- c("Log_CPM", "Run")
log_cpm_long$Run <- as.character(log_cpm_long$Run)
log_cpm_long$Fibrosis <- sample_table$fibrosis_group[match(log_cpm_long$Run, sample_table$Run)]

order_runs <- sample_table$Run[order(sample_table$fibrosis_group, sample_table$Run)]
log_cpm_long$Run <- factor(log_cpm_long$Run, levels = order_runs)

boxplot_expr <- ggplot(log_cpm_long, aes(x = Run, y = Log_CPM, fill = Fibrosis)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.35, alpha = 0.85) +
  scale_fill_manual(values = pal_fibrosis) +
  labs(
    title = "Expression distribution after TMM normalization",
    x     = "Samples",
    y     = "log2-CPM",
    fill  = "Fibrosis"
  ) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))

ggsave("results/qc_plots/log_cpm_distribution.png", boxplot_expr, width = 11, height = 6, dpi = 300)

density_plot <- ggplot(log_cpm_long, aes(x = Log_CPM, group = Run, color = Fibrosis)) +
  geom_density(alpha = 0.35, linewidth = 0.45) +
  scale_color_manual(values = pal_fibrosis) +
  labs(
    title = "Expression density profiles after TMM normalization",
    x     = "log2-CPM",
    y     = "Density",
    color = "Fibrosis"
  ) +
  theme_classic(base_size = 12)

ggsave("results/qc_plots/log_cpm_density.png", density_plot, width = 9, height = 6, dpi = 300)


# 6. Анализ главных компонент (PCA)

pca <- prcomp(t(log_cpm), center = TRUE, scale. = FALSE)
pca_variance <- (pca$sdev^2 / sum(pca$sdev^2)) * 100

cat("\nДоля объяснённой дисперсии (PC1-PC5, %):\n")
print(round(pca_variance[1:5], 2))

scree_df <- data.frame(
  PC       = factor(paste0("PC", 1:10), levels = paste0("PC", 1:10)),
  Variance = pca_variance[1:10]
)

scree_plot <- ggplot(scree_df, aes(x = PC, y = Variance)) +
  geom_col(fill = "#2B6CB0", width = 0.65, alpha = 0.85) +
  geom_text(aes(label = sprintf("%.1f%%", Variance)), vjust = -0.4, size = 3.2) +
  ylim(0, max(scree_df$Variance) * 1.18) +
  labs(title = "PCA scree plot", x = "Principal Component", y = "Variance explained (%)") +
  theme_classic(base_size = 12)

ggsave("results/qc_plots/pca_scree_plot.png", scree_plot, width = 8, height = 5, dpi = 300)


# 7. Поиск потенциальных выбросов (корреляция и PCA 3*MAD)

sample_cor <- cor(log_cpm, method = "pearson")
cor_no_diag <- sample_cor
diag(cor_no_diag) <- NA_real_

median_correlation    <- apply(cor_no_diag, 2, median, na.rm = TRUE)
correlation_threshold <- median(median_correlation) - 3 * mad(median_correlation)
correlation_outlier   <- median_correlation < correlation_threshold

pc1_z <- ave(pca$x[, 1], sample_table$fibrosis_group, FUN = function(x) abs(x - median(x)) / mad(x))
pc2_z <- ave(pca$x[, 2], sample_table$fibrosis_group, FUN = function(x) abs(x - median(x)) / mad(x))

pc1_group_outlier <- pc1_z > 3
pc2_group_outlier <- pc2_z > 3

outlier_details <- data.frame(
  Run                 = colnames(log_cpm),
  Fibrosis            = qc_metrics$Fibrosis,
  Sex                 = qc_metrics$Sex,
  Genotype            = qc_metrics$Genotype,
  Library_Size        = qc_metrics$Library_Size,
  Zero_Fraction       = qc_metrics$Zero_Fraction,
  TMM_Norm_Factor     = qc_metrics$TMM_Norm_Factor,
  Median_Correlation  = median_correlation,
  Correlation_Outlier = correlation_outlier,
  PC1_Group_Outlier   = pc1_group_outlier,
  PC2_Group_Outlier   = pc2_group_outlier,
  Potential_Outlier   = correlation_outlier | pc1_group_outlier | pc2_group_outlier,
  stringsAsFactors    = FALSE
)

outlier_details_sorted <- outlier_details[order(outlier_details$Potential_Outlier, decreasing = TRUE), ]
write.csv(outlier_details_sorted, "results/outlier_details.csv", row.names = FALSE)

excluded_samples <- outlier_details$Run[outlier_details$Potential_Outlier]
cat("\nПотенциальные выбросы:", paste(excluded_samples, collapse = ", "), "\n")


# 8. Визуализация PCA и тепловая карта корреляций

pca_data <- data.frame(
  Run                   = rownames(pca$x),
  PC1                   = pca$x[, 1],
  PC2                   = pca$x[, 2],
  Fibrosis              = sample_table$fibrosis_group,
  Sex                   = sample_table$sex,
  Genotype              = sample_table$genotype,
  Library_Size_Millions = qc_metrics$Library_Size_Millions,
  Potential_Outlier     = outlier_details$Potential_Outlier,
  stringsAsFactors      = FALSE
)

p_pca_fib <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Fibrosis)) +
  geom_point(size = 3, alpha = 0.85) +
  stat_ellipse(level = 0.95, linetype = "dashed", linewidth = 0.5, show.legend = FALSE) +
  scale_color_manual(values = pal_fibrosis) +
  labs(
    title = "PCA by fibrosis stage",
    x     = sprintf("PC1 (%.2f%%)", pca_variance[1]),
    y     = sprintf("PC2 (%.2f%%)", pca_variance[2]),
    color = "Fibrosis stage"
  ) +
  theme_classic(base_size = 12)

ggsave("results/qc_plots/pca_fibrosis.png", p_pca_fib, width = 8.5, height = 6.5, dpi = 300)

p_pca_sex <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Sex)) +
  geom_point(size = 3, alpha = 0.85) +
  labs(
    title = "PCA by biological sex",
    x     = sprintf("PC1 (%.2f%%)", pca_variance[1]),
    y     = sprintf("PC2 (%.2f%%)", pca_variance[2]),
    color = "Sex"
  ) +
  theme_classic(base_size = 12)

ggsave("results/qc_plots/pca_sex.png", p_pca_sex, width = 8.5, height = 6.5, dpi = 300)

p_pca_geno <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Genotype)) +
  geom_point(size = 3, alpha = 0.85) +
  scale_color_manual(values = pal_genotype) +
  labs(
    title = "PCA by HCV genotype",
    x     = sprintf("PC1 (%.2f%%)", pca_variance[1]),
    y     = sprintf("PC2 (%.2f%%)", pca_variance[2]),
    color = "HCV genotype"
  ) +
  theme_classic(base_size = 12)

ggsave("results/qc_plots/pca_genotype.png", p_pca_geno, width = 8.5, height = 6.5, dpi = 300)

cor_annot <- data.frame(
  Fibrosis  = sample_table$fibrosis_group,
  Sex       = sample_table$sex,
  Genotype  = sample_table$genotype,
  row.names = sample_table$Run
)

png("results/qc_plots/sample_correlation_heatmap.png", width = 2200, height = 2000, res = 220)
pheatmap(
  sample_cor,
  annotation_col    = cor_annot,
  annotation_row    = cor_annot,
  annotation_colors = list(Fibrosis = pal_fibrosis, Genotype = pal_genotype),
  color             = colorRampPalette(brewer.pal(9, "YlGnBu"))(100),
  fontsize          = 8,
  main              = "Sample-to-sample Pearson correlation (log2-CPM)"
)
dev.off()


# 9. Сохранение результатов QC

write.csv(qc_metrics, "results/qc_metrics.csv", row.names = FALSE)

saveRDS(
  list(
    dge                = y,
    keep_genes         = keep_genes,
    design_formula     = design_formula,
    log_cpm            = log_cpm,
    pca                = pca,
    qc_metrics         = qc_metrics,
    outlier_details    = outlier_details_sorted,
    potential_outliers = excluded_samples
  ),
  "data/processed/qc_results.rds"
)

writeLines(capture.output(sessionInfo()), "results/logs/02_sessionInfo.txt")
cat("\nКонтроль качества завершён.\n")
