script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
script_dir <- dirname(normalizePath(script_file, mustWork=TRUE))
output_dir <- file.path(script_dir, "results")
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
setwd(output_dir)
dds <- readRDS(file.path(script_dir, "../01_differential_expression/results/dds_fitted.rds"))
res_df <- readRDS(file.path(script_dir, "../01_differential_expression/results/DESeq2_results.rds"))


library(DESeq2)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(clusterProfiler)
library(ReactomePA)


# Fix independent seeds before ranking and each stochastic enrichment fit.
base_seed <- as.integer(Sys.getenv("ID3_GSEA_SEED", "0"))

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
# clusterProfiler supplies nproc internally; pin its registered backend instead.
BiocParallel::register(BiocParallel::SerialParam())
set.seed(base_seed)
res_shr <- lfcShrink(dds, coef = "group_KD_vs_Control", type = "apeglm")

# Use the shrunken log2 fold changes for ranking.
geneList <- res_shr$log2FoldChange
names(geneList) <- res_df$symbol[match(rownames(res_shr), res_df$ENSEMBL)]

# Remove missing names and nonfinite ranking values.
keep <- !is.na(names(geneList)) & !is.na(geneList) & is.finite(geneList)
geneList <- geneList[keep]

# For duplicate symbols, retain the value with the largest absolute magnitude.
geneList <- geneList[order(abs(geneList), decreasing = TRUE)]
geneList <- geneList[!duplicated(names(geneList))]

# Sort the signed ranking in decreasing order for GSEA.
geneList <- sort(geneList, decreasing = TRUE)


set.seed(base_seed + 1L)
gsea_go_bp <- gseGO(
  geneList = geneList,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  keyType = "SYMBOL",
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  minGSSize = 10,
  maxGSSize = 500
)

entrez <- mapIds(
  org.Hs.eg.db,
  keys = names(geneList),         # Ranking names are gene symbols.
  keytype = "SYMBOL",
  column = "ENTREZID",
  multiVals = "first"
)

geneList_reactome <- geneList[!is.na(entrez)]
names(geneList_reactome) <- entrez[!is.na(entrez)]
geneList_reactome <- sort(geneList_reactome, decreasing = TRUE)

# Run native Reactome GSEA; readable conversion follows the fit.
set.seed(base_seed + 2L)
gsea_reactome <- ReactomePA::gsePathway(
  geneList = geneList_reactome,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  minGSSize = 10,
  maxGSSize = 500
)


term2gene_h <- read.delim(
  file.path(script_dir, "../../input_data/human_SMC_ID3_KD_bulk_RNAseq/reference/msigdb_Hallmark_2025.1.Hs.tsv"),
  colClasses = "character"
)

set.seed(base_seed + 3L)
gsea_hallmark <- GSEA(
  geneList = geneList,          # SYMBOL geneList
  TERM2GENE = term2gene_h,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  minGSSize = 10,
  maxGSSize = 500
)


reactome_readable <- setReadable(gsea_reactome,OrgDb=org.Hs.eg.db,keyType="ENTREZID")


write.csv(gsea_go_bp@result,"GSEA_GO_BP_ALL_TESTED.csv",row.names=FALSE)
write.csv(reactome_readable@result,"GSEA_Reactome_ALL_TESTED.csv",row.names=FALSE)
write.csv(gsea_hallmark@result,"GSEA_Hallmark_ALL_TESTED.csv",row.names=FALSE)
