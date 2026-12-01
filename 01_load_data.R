# 1. Создание директорий

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/logs", recursive = TRUE, showWarnings = FALSE)


# 2. Загрузка исходных данных

counts <- read.delim(
  "data/raw/raw-counts.tsv",
  header = TRUE,
  sep = "\t",
  quote = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

design <- read.delim(
  "data/metadata/experiment-design.tsv",
  header = TRUE,
  sep = "\t",
  quote = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cat("Размер таблицы counts:", paste(dim(counts), collapse = " x "), "\n")
cat("Размер таблицы design:", paste(dim(design), collapse = " x "), "\n")


# 3. Выравнивание образцов и отбор HCV генотипов 1 и 3

sample_cols <- setdiff(colnames(counts), c("Gene ID", "Gene Name"))
design <- design[match(sample_cols, design$Run), , drop = FALSE]
rownames(design) <- NULL

target_genotypes <- c(
  "Hepatitis C virus genotype 1",
  "Hepatitis C virus genotype 3"
)

hcv_design <- design[
  design$`Sample Characteristic[infect]` %in% target_genotypes,
  ,
  drop = FALSE
]

hcv_design$genotype <- factor(
  ifelse(
    hcv_design$`Sample Characteristic[infect]` == "Hepatitis C virus genotype 1",
    "Genotype_1",
    "Genotype_3"
  ),
  levels = c("Genotype_1", "Genotype_3")
)

cat("\nКоличество образцов HCV:", nrow(hcv_design), "\n")
print(table(hcv_design$genotype))


# 4. Кодирование стадий фиброза METAVIR

fibrosis_stage <- hcv_design$`Sample Characteristic[fibrosis stage]`

metavir_map <- c(
  "METAVIR fibrosis score 0" = 0L,
  "METAVIR fibrosis score 1" = 1L,
  "METAVIR fibrosis score 2" = 2L,
  "METAVIR fibrosis score 3" = 3L,
  "METAVIR fibrosis score 4" = 4L
)
hcv_design$metavir_score <- unname(metavir_map[fibrosis_stage])

hcv_design$metavir_stage <- factor(
  paste0("F", hcv_design$metavir_score),
  levels = paste0("F", 0:4),
  ordered = TRUE
)

hcv_design$fibrosis_group <- factor(
  ifelse(hcv_design$metavir_score %in% 0:2, "F0-F2", "F3-F4"),
  levels = c("F0-F2", "F3-F4")
)

cat("\nРаспределение по группам фиброза:\n")
print(table(hcv_design$fibrosis_group))

cat("\nРаспределение по исходным стадиям METAVIR:\n")
print(table(fibrosis_stage))


# 5. Распределение по полу и генотипу HCV

hcv_design$sex <- factor(trimws(as.character(hcv_design$`Sample Characteristic[sex]`)))

cat("\nКросс-таблица: фиброз x пол:\n")
tab_fib_sex <- table(hcv_design$fibrosis_group, hcv_design$sex)
print(tab_fib_sex)
cat("Точный тест Фишера (фиброз vs пол): p =", signif(fisher.test(tab_fib_sex)$p.value, 3), "\n")

cat("\nКросс-таблица: фиброз x генотип HCV:\n")
tab_fib_geno <- table(hcv_design$fibrosis_group, hcv_design$genotype)
print(tab_fib_geno)
cat("Точный тест Фишера (фиброз vs генотип): p =", signif(fisher.test(tab_fib_geno)$p.value, 3), "\n")


# 6. Формирование матрицы счётчиков HCV

gene_annotation <- counts[, c("Gene ID", "Gene Name"), drop = FALSE]
gene_annotation$`Gene ID` <- as.character(gene_annotation$`Gene ID`)
gene_annotation$`Gene Name` <- as.character(gene_annotation$`Gene Name`)

count_matrix <- as.matrix(counts[, hcv_design$Run, drop = FALSE])
storage.mode(count_matrix) <- "integer"
rownames(count_matrix) <- gene_annotation$`Gene ID`

cat("\nРазмер матрицы HCV:", paste(dim(count_matrix), collapse = " x "), "\n")


# 7. Сохранение подготовленных данных

prepared_data <- list(
  counts = count_matrix,
  gene_annotation = gene_annotation,
  sample_table = hcv_design
)

saveRDS(prepared_data, "data/processed/hcv_data.rds")
write.csv(hcv_design, "results/hcv_sample_table.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "results/logs/01_sessionInfo.txt")

cat("\nПодготовка данных завершена.\n")
