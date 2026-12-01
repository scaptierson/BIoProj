# 1. Подключение библиотек

library(edgeR)
library(limma)
library(DESeq2)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(VennDiagram)
library(futile.logger)
library(org.Hs.eg.db)
library(clusterProfiler)
library(enrichplot)
library(AnnotationDbi)
library(grid)

invisible(flog.threshold(ERROR, name = "VennDiagramLogger"))

THRESHOLD_FDR    <- 0.05
THRESHOLD_LOG2FC <- 1.0

dir.create("results/DE/plots", recursive = TRUE, showWarnings = FALSE)
dir.create("results/DE/enrichment", recursive = TRUE, showWarnings = FALSE)
dir.create("results/logs", recursive = TRUE, showWarnings = FALSE)

pal_status <- c(
  "Upregulated"     = "#C53030",
  "Downregulated"   = "#2B6CB0",
  "Not significant" = "grey75"
)
pal_fibrosis <- c("F0-F2" = "#2B6CB0", "F3-F4" = "#C53030")
pal_genotype <- c("Genotype_1" = "#2F855A", "Genotype_3" = "#D69E2E")


# 2. Загрузка данных и построение матрицы дизайна

prepared_data   <- readRDS("data/processed/hcv_data.rds")
count_matrix    <- prepared_data$counts
sample_table    <- prepared_data$sample_table
gene_annotation <- prepared_data$gene_annotation

sample_table$fibrosis_group <- factor(sample_table$fibrosis_group, levels = c("F0-F2", "F3-F4"))
sample_table$sex            <- factor(sample_table$sex)
sample_table$genotype       <- factor(sample_table$genotype, levels = c("Genotype_1", "Genotype_3"))

design_formula <- ~ sex + genotype + fibrosis_group
design_matrix  <- model.matrix(design_formula, data = sample_table)


# 3. Фильтрация генов и TMM-нормализация

y          <- DGEList(counts = count_matrix, samples = sample_table)
keep_genes <- filterByExpr(y, design = design_matrix)
y          <- y[keep_genes, , keep.lib.sizes = FALSE]
y          <- calcNormFactors(y, method = "TMM")

filtered_gene_ids <- rownames(y)
write.csv(data.frame(Gene_ID = filtered_gene_ids), "results/DE/filtered_genes_universe.csv", row.names = FALSE)


# 4. Метод 1: limma-voom

png("results/DE/plots/voom_mean_variance_weights.png", width = 2200, height = 1100, res = 200)
v <- voomWithQualityWeights(y, design_matrix, plot = TRUE)
dev.off()

fit_voom <- eBayes(lmFit(v, design_matrix))
results_voom <- topTable(
  fit_voom,
  coef          = "fibrosis_groupF3-F4",
  number        = Inf,
  adjust.method = "BH",
  sort.by       = "P"
)
results_voom$Gene_ID <- rownames(results_voom)
results_voom$FDR     <- results_voom$adj.P.Val

write.csv(results_voom, "results/DE/limma_voom_F3F4_vs_F0F2.csv", row.names = FALSE)


# 5. Метод 2: edgeR (Quasi-Likelihood F-test)

y_edger    <- estimateDisp(y, design_matrix)
fit_edger  <- glmQLFit(y_edger, design_matrix)
test_edger <- glmQLFTest(fit_edger, coef = "fibrosis_groupF3-F4")
results_edger <- topTags(
  test_edger,
  n             = Inf,
  adjust.method = "BH",
  sort.by       = "P"
)$table
results_edger$Gene_ID <- rownames(results_edger)

write.csv(results_edger, "results/DE/edgeR_F3F4_vs_F0F2.csv", row.names = FALSE)


# 6. Метод 3: DESeq2 (с LFC shrinkage apeglm)

col_data <- sample_table
rownames(col_data) <- col_data$Run

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix[keep_genes, , drop = FALSE],
  colData   = col_data,
  design    = design_formula
)
dds <- DESeq(dds, quiet = TRUE)

deseq_coef     <- grep("^fibrosis_group", resultsNames(dds), value = TRUE)[1]
res_deseq_raw  <- results(dds, name = deseq_coef, alpha = THRESHOLD_FDR)
res_deseq_shrk <- lfcShrink(dds, coef = deseq_coef, res = res_deseq_raw, type = "apeglm", quiet = TRUE)

results_deseq <- as.data.frame(res_deseq_shrk)
results_deseq$log2FoldChange_raw <- as.data.frame(res_deseq_raw)$log2FoldChange
results_deseq$Gene_ID <- rownames(results_deseq)
results_deseq$FDR     <- results_deseq$padj

write.csv(results_deseq, "results/DE/DESeq2_F3F4_vs_F0F2.csv", row.names = FALSE)


# 7. Сравнение трёх методов и отбор консенсусных генов

sig_voom  <- results_voom[!is.na(results_voom$FDR) & results_voom$FDR < THRESHOLD_FDR & abs(results_voom$logFC) > THRESHOLD_LOG2FC, ]
sig_edger <- results_edger[!is.na(results_edger$FDR) & results_edger$FDR < THRESHOLD_FDR & abs(results_edger$logFC) > THRESHOLD_LOG2FC, ]
sig_deseq <- results_deseq[!is.na(results_deseq$FDR) & results_deseq$FDR < THRESHOLD_FDR & abs(results_deseq$log2FoldChange) > THRESHOLD_LOG2FC, ]

genes_voom  <- sig_voom$Gene_ID
genes_edger <- sig_edger$Gene_ID
genes_deseq <- sig_deseq$Gene_ID

common_genes          <- Reduce(intersect, list(genes_voom, genes_edger, genes_deseq))
all_significant_genes <- Reduce(union, list(genes_voom, genes_edger, genes_deseq))

method_comparison <- data.frame(
  Gene_ID    = all_significant_genes,
  limma_voom = all_significant_genes %in% genes_voom,
  edgeR      = all_significant_genes %in% genes_edger,
  DESeq2     = all_significant_genes %in% genes_deseq,
  stringsAsFactors = FALSE
)
method_comparison$Methods_Count <- rowSums(method_comparison[, c("limma_voom", "edgeR", "DESeq2")])

write.csv(method_comparison, "results/DE/method_comparison.csv", row.names = FALSE)
write.csv(data.frame(Gene_ID = common_genes), "results/DE/common_genes_all_methods.csv", row.names = FALSE)

voom_fc  <- setNames(results_voom$logFC, results_voom$Gene_ID)
edger_fc <- setNames(results_edger$logFC, results_edger$Gene_ID)
deseq_fc <- setNames(results_deseq$log2FoldChange, results_deseq$Gene_ID)

voom_fdr  <- setNames(results_voom$FDR, results_voom$Gene_ID)
edger_fdr <- setNames(results_edger$FDR, results_edger$Gene_ID)
deseq_fdr <- setNames(results_deseq$FDR, results_deseq$Gene_ID)

common_results <- data.frame(
  Gene_ID           = common_genes,
  limma_voom_log2FC = unname(voom_fc[common_genes]),
  edgeR_log2FC      = unname(edger_fc[common_genes]),
  DESeq2_log2FC     = unname(deseq_fc[common_genes]),
  limma_voom_FDR    = unname(voom_fdr[common_genes]),
  edgeR_FDR         = unname(edger_fdr[common_genes]),
  DESeq2_FDR        = unname(deseq_fdr[common_genes]),
  stringsAsFactors  = FALSE
)

common_results$Same_Direction <- with(
  common_results,
  sign(limma_voom_log2FC) == sign(edgeR_log2FC) & sign(edgeR_log2FC) == sign(DESeq2_log2FC)
)

consistent_genes <- common_results[common_results$Same_Direction, ]
consistent_genes$Mean_log2FC <- rowMeans(consistent_genes[, c("limma_voom_log2FC", "edgeR_log2FC", "DESeq2_log2FC")])
consistent_genes$Direction   <- ifelse(consistent_genes$Mean_log2FC > 0, "Upregulated", "Downregulated")
consistent_genes <- consistent_genes[order(abs(consistent_genes$Mean_log2FC), decreasing = TRUE), ]

consistent_genes_annotated <- merge(
  consistent_genes,
  gene_annotation,
  by.x  = "Gene_ID",
  by.y  = "Gene ID",
  all.x = TRUE,
  sort  = FALSE
)

write.csv(common_results, "results/DE/common_genes_log2FC.csv", row.names = FALSE)
write.csv(consistent_genes, "results/DE/consistent_genes.csv", row.names = FALSE)
write.csv(consistent_genes_annotated, "results/DE/consistent_genes_annotated.csv", row.names = FALSE)
write.csv(consistent_genes_annotated[consistent_genes_annotated$Direction == "Upregulated", ], "results/DE/upregulated_genes.csv", row.names = FALSE)
write.csv(consistent_genes_annotated[consistent_genes_annotated$Direction == "Downregulated", ], "results/DE/downregulated_genes.csv", row.names = FALSE)

cat("Согласованных консенсусных генов:", nrow(consistent_genes), "\n")


# 8. Volcano plots, MA plots, диаграмма Венна и тепловая карта топ-50 генов

gene_sym_lookup <- setNames(gene_annotation$`Gene Name`, gene_annotation$`Gene ID`)

make_volcano <- function(data, logfc_col, fdr_col, method_name, output_file) {
  plot_data <- data.frame(
    Gene_ID = as.character(data$Gene_ID),
    log2FC  = data[[logfc_col]],
    FDR     = data[[fdr_col]],
    stringsAsFactors = FALSE
  )
  plot_data <- plot_data[is.finite(plot_data$log2FC) & is.finite(plot_data$FDR), ]
  plot_data$neg_log10_FDR <- -log10(pmax(plot_data$FDR, .Machine$double.xmin))

  plot_data$Status <- "Not significant"
  plot_data$Status[plot_data$FDR < THRESHOLD_FDR & plot_data$log2FC > THRESHOLD_LOG2FC]  <- "Upregulated"
  plot_data$Status[plot_data$FDR < THRESHOLD_FDR & plot_data$log2FC < -THRESHOLD_LOG2FC] <- "Downregulated"
  plot_data$Status <- factor(plot_data$Status, levels = c("Upregulated", "Downregulated", "Not significant"))

  plot_data$Label <- unname(gene_sym_lookup[plot_data$Gene_ID])
  sig_sub    <- plot_data[plot_data$Status != "Not significant", ]
  top_labels <- head(sig_sub[order(sig_sub$FDR), ], 12)

  p <- ggplot(plot_data, aes(x = log2FC, y = neg_log10_FDR, color = Status)) +
    geom_point(alpha = 0.65, size = 1.2) +
    geom_vline(xintercept = c(-THRESHOLD_LOG2FC, THRESHOLD_LOG2FC), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(THRESHOLD_FDR), linetype = "dashed", color = "grey40") +
    geom_text_repel(data = top_labels, aes(label = Label), size = 3, color = "black", max.overlaps = 20, show.legend = FALSE) +
    scale_color_manual(values = pal_status, drop = FALSE) +
    labs(
      title = paste("Volcano plot:", method_name),
      x     = "log2 Fold Change (F3-F4 vs F0-F2)",
      y     = "-log10(FDR)",
      color = "Regulation"
    ) +
    theme_classic(base_size = 12)

  ggsave(output_file, p, width = 8.5, height = 6.5, dpi = 300)
}

make_volcano(results_voom,  "logFC",          "FDR", "limma-voom", "results/DE/plots/volcano_limma_voom.png")
make_volcano(results_edger, "logFC",          "FDR", "edgeR",      "results/DE/plots/volcano_edgeR.png")
make_volcano(results_deseq, "log2FoldChange", "FDR", "DESeq2",     "results/DE/plots/volcano_DESeq2.png")

venn_plot <- venn.diagram(
  x        = list("limma-voom" = genes_voom, "edgeR" = genes_edger, "DESeq2" = genes_deseq),
  filename = NULL,
  fill     = c("#4E79A7", "#F28E2B", "#59A14F"),
  alpha    = 0.5,
  cex      = 1.3,
  cat.cex  = 1.2,
  main     = "Overlap of significantly differentially expressed genes"
)
png("results/DE/plots/venn_methods.png", width = 1800, height = 1600, res = 220)
grid.newpage()
grid.draw(venn_plot)
dev.off()

cov_cols <- setdiff(colnames(design_matrix), c("(Intercept)", "fibrosis_groupF3-F4"))
expr_for_heatmap <- removeBatchEffect(
  v$E,
  covariates = design_matrix[, cov_cols, drop = FALSE],
  design     = model.matrix(~ fibrosis_group, data = sample_table)
)

top_ids        <- head(consistent_genes$Gene_ID, 50)
heatmap_matrix <- expr_for_heatmap[top_ids, , drop = FALSE]
rownames(heatmap_matrix) <- make.unique(unname(gene_sym_lookup[rownames(heatmap_matrix)]))

sample_annotation <- data.frame(
  Fibrosis  = sample_table$fibrosis_group,
  Sex       = sample_table$sex,
  Genotype  = sample_table$genotype,
  row.names = sample_table$Run
)

png("results/DE/plots/heatmap_top50.png", width = 2400, height = 2500, res = 220)
pheatmap(
  heatmap_matrix,
  scale             = "row",
  annotation_col    = sample_annotation,
  annotation_colors = list(Fibrosis = pal_fibrosis, Genotype = pal_genotype),
  color             = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  clustering_method = "ward.D2",
  fontsize_row      = 7,
  main              = "Top 50 consensus DE genes (covariate-adjusted log2-CPM)"
)
dev.off()


# 9. Функциональный анализ обогащения (GO: BP, MF, CC)

universe_ensembl <- unique(sub("\\.[0-9]+$", "", filtered_gene_ids))
target_ensembl   <- unique(sub("\\.[0-9]+$", "", consistent_genes$Gene_ID))

go_bp <- enrichGO(
  gene          = target_ensembl,
  universe      = universe_ensembl,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENSEMBL",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE
)

go_mf <- enrichGO(
  gene          = target_ensembl,
  universe      = universe_ensembl,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENSEMBL",
  ont           = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE
)

go_cc <- enrichGO(
  gene          = target_ensembl,
  universe      = universe_ensembl,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENSEMBL",
  ont           = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE
)

write.csv(as.data.frame(go_bp), "results/DE/enrichment/GO_BP.csv", row.names = FALSE)
write.csv(as.data.frame(go_mf), "results/DE/enrichment/GO_MF.csv", row.names = FALSE)
write.csv(as.data.frame(go_cc), "results/DE/enrichment/GO_CC.csv", row.names = FALSE)

p_go_bp <- dotplot(go_bp, showCategory = 15) + ggtitle("GO Biological Process")
ggsave("results/DE/enrichment/GO_BP_dotplot.png", p_go_bp, width = 9.5, height = 7.5, dpi = 300)


# 10. Сохранение результатов DE

saveRDS(
  list(
    design_formula    = design_formula,
    results_voom      = results_voom,
    results_edger     = results_edger,
    results_deseq     = results_deseq,
    method_comparison = method_comparison,
    consistent_genes  = consistent_genes_annotated,
    go_results        = list(BP = go_bp, MF = go_mf, CC = go_cc)
  ),
  "data/processed/de_results.rds"
)

writeLines(capture.output(sessionInfo()), "results/logs/03_sessionInfo.txt")
cat("\nАнализ дифференциальной экспрессии завершён.\n")
