#!/usr/bin/env Rscript
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
script_dir <- dirname(normalizePath(script_file, mustWork=TRUE))
package_root <- normalizePath(file.path(script_dir, "../.."), mustWork=TRUE)

source(file.path(package_root, "shared", "limma_helpers.R"))

input_dir <- file.path(package_root, "input_data", "human_plaque_microarray_GSE163154", "source_inputs")
result_dir <- file.path(script_dir, "results")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

matrix_file <- file.path(input_dir, "GSE163154_series_matrix.txt.gz")
annotation_file <- file.path(package_root, "input_data", "human_plaque_microarray_GSE163154", "reference", "GPL6104.annot.gz")

geo_lines <- readLines(gzfile(matrix_file), warn = FALSE)
table_begin <- grep("^!series_matrix_table_begin", geo_lines)
table_end <- grep("^!series_matrix_table_end", geo_lines)
if (length(table_begin) != 1 || length(table_end) != 1) stop("Could not locate GEO expression table boundaries")

expression_df <- utils::read.delim(
  gzfile(matrix_file),
  skip = table_begin,
  nrows = table_end - table_begin - 2,
  check.names = FALSE,
  quote = "\"",
  stringsAsFactors = FALSE
)
probe_ids <- expression_df[[1]]
probe_expression <- as.matrix(expression_df[, -1, drop = FALSE])
storage.mode(probe_expression) <- "double"
rownames(probe_expression) <- probe_ids

sample_titles <- extract_series_field(geo_lines, "!Sample_title")
sample_accessions <- extract_series_field(geo_lines, "!Sample_geo_accession")
sample_characteristics <- extract_series_field(geo_lines, "!Sample_characteristics_ch1")
if (!identical(colnames(probe_expression), sample_accessions)) stop("GEO expression columns do not match sample accessions")

condition <- ifelse(grepl("^classification: IPH$", sample_characteristics), "IPH", "non_IPH")
sample_metadata <- data.frame(
  sample_accession = sample_accessions,
  sample_title = sample_titles,
  condition = condition,
  GEO_characteristic = sample_characteristics,
  patient_id = NA_character_,
  pairing_status = "Patient identifiers are not published per GSM; unpaired model used",
  stringsAsFactors = FALSE
)
utils::write.csv(sample_metadata, file.path(result_dir, "GSE163154_sample_metadata.csv"), row.names = FALSE)

annotation_lines <- readLines(gzfile(annotation_file), warn = FALSE)
annotation_begin <- grep("^!platform_table_begin", annotation_lines)
annotation_end <- grep("^!platform_table_end", annotation_lines)
if (length(annotation_begin) != 1 || length(annotation_end) != 1) stop("Could not locate GPL6104 annotation table")
annotation <- utils::read.delim(
  gzfile(annotation_file),
  skip = annotation_begin,
  nrows = annotation_end - annotation_begin - 2,
  check.names = FALSE,
  quote = "",
  stringsAsFactors = FALSE
)
annotation <- annotation[match(probe_ids, annotation$ID), , drop = FALSE]
if (any(annotation$ID != probe_ids)) stop("GPL6104 annotation did not align to all expression probes")

gene_symbol <- trimws(annotation[["Gene symbol"]])
valid_gene_symbol <- !is.na(gene_symbol) & gene_symbol != "" & gene_symbol != "---" & !grepl("///", gene_symbol, fixed = TRUE)
gene_expression <- collapse_rows_mean(probe_expression[valid_gene_symbol, , drop = FALSE], gene_symbol[valid_gene_symbol])
probe_counts <- as.integer(table(factor(gene_symbol[valid_gene_symbol], levels = rownames(gene_expression))))
names(probe_counts) <- rownames(gene_expression)

condition_factor <- factor(condition, levels = c("non_IPH", "IPH"))
design <- stats::model.matrix(~ 0 + condition_factor)
colnames(design) <- levels(condition_factor)
contrast <- limma::makeContrasts(IPH_vs_non_IPH = IPH - non_IPH, levels = design)

gene_fit <- limma::lmFit(gene_expression, design)
gene_fit <- limma::contrasts.fit(gene_fit, contrast)
gene_fit <- limma::eBayes(gene_fit)
gene_de <- limma::topTable(gene_fit, coef = "IPH_vs_non_IPH", number = Inf, sort.by = "none")
gene_de$gene_symbol <- rownames(gene_de)
gene_de$n_probes_averaged <- probe_counts[gene_de$gene_symbol]
gene_de <- gene_de[, c("gene_symbol", "n_probes_averaged", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]
colnames(gene_de)[colnames(gene_de) == "logFC"] <- "log2FC_IPH_vs_non_IPH"
gene_de <- gene_de[order(gene_de$P.Value, -abs(gene_de$t), na.last = TRUE), ]
utils::write.csv(gene_de, file.path(result_dir, "GSE163154_IPH_vs_non_IPH_gene_level_DE_ALL.csv"), row.names = FALSE)

