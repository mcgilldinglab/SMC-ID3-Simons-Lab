script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
script_dir <- dirname(normalizePath(script_file, mustWork=TRUE))
output_dir <- file.path(script_dir, "results")
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
setwd(output_dir)


library(DESeq2)
library(org.Hs.eg.db)
library(AnnotationDbi)
dds_unfit <- readRDS(file.path(output_dir, "unfit_dds.rds"))

dds <- DESeq(dds_unfit)

res <- results(dds, contrast = c("group", "KD", "Control"))
res_df <- as.data.frame(res)


res_df$symbol <- mapIds(
  org.Hs.eg.db,
  keys = rownames(res_df),
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"
)

res_df$ENSEMBL <- rownames(res_df)

res_df <- res_df[, c(
  "ENSEMBL", "symbol",
  "baseMean", "log2FoldChange", "lfcSE",
  "stat", "pvalue", "padj"
)]


res_df <- res_df[order(res_df$padj), ]

write.csv(res_df, file = "bulk_all_results.csv", quote = FALSE)

saveRDS(dds, file="dds_fitted.rds")
saveRDS(res_df, file="DESeq2_results.rds")

# Variance-stabilized expression for the heatmap.
vst_matrix <- assay(vst(dds_unfit, blind = TRUE))
vst_symbols <- res_df$symbol[match(rownames(vst_matrix), res_df$ENSEMBL)]
vst_table <- data.frame(ENSEMBL = rownames(vst_matrix), symbol = vst_symbols,
                        vst_matrix, check.names = FALSE)
write.table(vst_table, "VST_all_nonzero_genes.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE)
