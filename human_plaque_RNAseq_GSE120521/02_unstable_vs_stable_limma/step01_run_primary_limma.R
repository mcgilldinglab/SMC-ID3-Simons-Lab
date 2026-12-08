#!/usr/bin/env Rscript
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
script_dir <- dirname(normalizePath(script_file, mustWork=TRUE))
package_root <- normalizePath(file.path(script_dir, "../.."), mustWork=TRUE)

source(file.path(package_root, "shared", "limma_helpers.R"))

input_dir <- file.path(package_root, "input_data", "human_plaque_RNAseq_GSE120521", "source_inputs")
result_dir <- file.path(script_dir, "results")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

xlsx_file <- file.path(input_dir, "GSE120521_Athero_RNAseq_FPKM.xlsx")
raw <- as.data.frame(readxl::read_excel(xlsx_file, sheet = 1))
fpkm_columns <- grep("_FPKM_(stable|unstable)$", colnames(raw), value = TRUE)

sample_metadata <- data.frame(
  expression_column = fpkm_columns,
  sample_accession = c("GSM3402504", "GSM3402505", "GSM3402506", "GSM3402507",
                       "GSM3402508", "GSM3402509", "GSM3402510", "GSM3402511"),
  patient = factor(rep(paste0("Patient", 1:4), each = 2), levels = paste0("Patient", 1:4)),
  condition = factor(rep(c("stable", "unstable"), 4), levels = c("stable", "unstable")),
  stringsAsFactors = FALSE
)
utils::write.csv(sample_metadata, file.path(result_dir, "GSE120521_sample_metadata.csv"), row.names = FALSE)

fpkm <- as.matrix(raw[, fpkm_columns, drop = FALSE])
storage.mode(fpkm) <- "double"
if (any(fpkm < 0, na.rm = TRUE)) stop("FPKM matrix contains negative values")

gene_symbol <- trimws(as.character(raw$name))
ensembl_id <- sub("\\.[0-9]+$", "", trimws(as.character(raw$ENSEMBL)))
valid_symbol <- !is.na(gene_symbol) & gene_symbol != "" & gene_symbol != "NA"
gene_key <- ifelse(valid_symbol, gene_symbol, ensembl_id)
valid_key <- !is.na(gene_key) & gene_key != ""

fpkm_gene <- collapse_rows_mean(fpkm[valid_key, , drop = FALSE], gene_key[valid_key])
log_expression <- log2(fpkm_gene + 1)
colnames(log_expression) <- sample_metadata$sample_accession
colnames(fpkm_gene) <- sample_metadata$sample_accession

ensembl_by_key <- tapply(ensembl_id[valid_key], gene_key[valid_key], function(x) paste(unique(x[x != ""]), collapse = ";"))
symbol_by_key <- tapply(gene_symbol[valid_key], gene_key[valid_key], function(x) {
  z <- unique(x[!is.na(x) & x != "" & x != "NA"])
  if (length(z) == 0) "" else z[1]
})
type_by_key <- tapply(as.character(raw$type[valid_key]), gene_key[valid_key], function(x) paste(unique(x[!is.na(x) & x != ""]), collapse = ";"))

design <- stats::model.matrix(~ sample_metadata$patient + sample_metadata$condition)
testable <- rowSums(fpkm_gene > 0, na.rm = TRUE) > 0 & apply(log_expression, 1, stats::var, na.rm = TRUE) > 0
fit <- limma::lmFit(log_expression[testable, , drop = FALSE], design)
fit <- limma::eBayes(fit)
coef_name <- "sample_metadata$conditionunstable"
de_fit <- limma::topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
de_fit$gene_key <- rownames(de_fit)

all_keys <- rownames(log_expression)
de <- data.frame(
  gene_key = all_keys,
  gene_symbol = unname(symbol_by_key[all_keys]),
  ensembl_id = unname(ensembl_by_key[all_keys]),
  gene_type = unname(type_by_key[all_keys]),
  mean_FPKM_stable = rowMeans(fpkm_gene[all_keys, sample_metadata$condition == "stable", drop = FALSE], na.rm = TRUE),
  mean_FPKM_unstable = rowMeans(fpkm_gene[all_keys, sample_metadata$condition == "unstable", drop = FALSE], na.rm = TRUE),
  tested_in_model = testable[all_keys],
  stringsAsFactors = FALSE
)
stat_columns <- c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")
fit_index <- match(de$gene_key, de_fit$gene_key)
for (column in stat_columns) de[[column]] <- de_fit[[column]][fit_index]
de$not_tested_reason <- ifelse(de$tested_in_model, "", "zero FPKM in all eight samples or zero variance")
de <- de[, c("gene_key", "gene_symbol", "ensembl_id", "gene_type", "mean_FPKM_stable", "mean_FPKM_unstable",
             "tested_in_model", "not_tested_reason", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]
colnames(de)[colnames(de) == "logFC"] <- "log2FC_unstable_vs_stable_log2FPKMplus1"
de <- de[order(de$P.Value, -abs(de$t), na.last = TRUE), ]
utils::write.csv(de, file.path(result_dir, "GSE120521_unstable_vs_stable_paired_gene_level_DE_ALL.csv"), row.names = FALSE)

ranked <- de[is.finite(de$t) & !is.na(de$gene_symbol) & de$gene_symbol != "", c("gene_symbol", "t")]
ranked <- ranked[!duplicated(ranked$gene_symbol), ]
colnames(ranked) <- c("gene_symbol", "signed_rank_moderated_t")
ranked <- ranked[order(ranked$signed_rank_moderated_t, decreasing = TRUE), ]
utils::write.csv(ranked, file.path(result_dir, "GSE120521_unstable_vs_stable_complete_signed_ranking.csv"), row.names = FALSE)

expr_out <- data.frame(gene_key = rownames(log_expression), log_expression, check.names = FALSE)
utils::write.csv(expr_out, gzfile(file.path(result_dir, "GSE120521_gene_level_log2_FPKM_plus1_expression.csv.gz")), row.names = FALSE)

