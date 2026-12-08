#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly=TRUE)
sample_id <- args[1]
script_file <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
here <- dirname(normalizePath(script_file,mustWork=TRUE))
root <- normalizePath(file.path(here,"../.."),mustWork=TRUE)
out <- file.path(here,"results")
for(d in c("tables","objects")) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
suppressPackageStartupMessages({library(CellChat); library(Matrix); library(future)})
future::plan("sequential")
options(future.globals.maxSize=12*1024^3)

say <- function(...) {cat(format(Sys.time()),sample_id,...,"\n"); flush.console()}
save_tsv <- function(x, name, compress=FALSE) {
  p <- file.path(out,"tables",paste0(sample_id,"_",name,".tsv",if(compress) ".gz" else ""))
  if(compress) {
    conn <- gzfile(p,"wt")
    on.exit(close(conn))
  } else {
    conn <- p
  }
  write.table(x,conn,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
groups <- c("A1","A3","A7","A8","A9","A10",paste0("S",0:8))
matrix_dir <- file.path(out,"inputs",sample_id)
x <- as(readMM(gzfile(file.path(matrix_dir,"logCP10k_gene_by_cell.mtx.gz"))),"CsparseMatrix")
rownames(x) <- read.delim(file.path(matrix_dir,"genes.tsv"))$gene
colnames(x) <- read.delim(file.path(matrix_dir,"barcodes.tsv"))$barcode
meta <- read.delim(file.path(out,"inputs",sample_id,"metadata.tsv"),row.names=1,check.names=FALSE)
meta$cellchat_label <- factor(meta$cellchat_label,levels=intersect(groups,unique(meta$cellchat_label)))
meta$samples <- factor(rep(sample_id,nrow(meta)))

db <- readRDS(file.path(root,"input_data/mouse_aortic_progression_scRNAseq/reference/CellChatDB_mouse_frozen.rds"))
db$interaction <- db$interaction[db$interaction$annotation %in%
  c("Secreted Signaling","ECM-Receptor","Cell-Cell Contact"),,drop=FALSE]
focus_names <- c("IL1B_IL1R1_IL1RAP","TNF_TNFRSF1A","TNF_TNFRSF1B")
focus <- db$interaction[match(focus_names,db$interaction$interaction_name),,drop=FALSE]
save_tsv(focus,"FOCUSED_DATABASE_ENTRIES")

base <- createCellChat(object=x,meta=meta,group.by="cellchat_label")
base@DB <- db
base <- subsetData(base)
ngroup <- table(base@idents)

compute <- function(object, measure, nboot, lr=NULL) {
  computeCommunProb(object,type=measure,trim=0.1,LR.use=lr,raw.use=TRUE,population.size=FALSE,
                    nboot=nboot,seed.use=1L,Kh=0.5,n=1)
}
save_model <- function(object, name) {
  rawnet <- object@net
  object <- filterCommunication(object,min.cells=10)
  object <- aggregateNet(object,thresh=0.05)
  if(any(object@net$prob>0 & object@net$pval<0.05)) {
    object <- computeCommunProbPathway(object,thresh=0.049999999)
  }
  score <- object@net$prob
  grid <- expand.grid(source=dimnames(score)[[1]],target=dimnames(score)[[2]],
                      interaction=dimnames(score)[[3]],stringsAsFactors=FALSE)
  grid$sample <- sample_id
  grid$model <- name
  grid$score_before_cell_filter <- as.vector(rawnet$prob)
  grid$score <- as.vector(score)
  grid$p_native <- as.vector(object@net$pval)
  grid$n_source <- unname(as.integer(ngroup[grid$source]))
  grid$n_target <- unname(as.integer(ngroup[grid$target]))
  grid$eligible <- grid$n_source>10 & grid$n_target>10
  grid$significant <- grid$eligible & grid$score>0 & grid$p_native<0.05
  grid$analysis_score <- ifelse(grid$eligible,grid$score,NA_real_)
  lookup <- match(grid$interaction,db$interaction$interaction_name)
  grid$pair_display <- db$interaction$interaction_name_2[lookup]
  grid$pathway <- db$interaction$pathway_name[lookup]
  grid$category <- db$interaction$annotation[lookup]
  save_tsv(grid,paste0(name,"_ALL_EDGES"),compress=TRUE)
  save_tsv(grid[grid$significant,,drop=FALSE],paste0(name,"_SIGNIFICANT_EDGES"))
  save_tsv(data.frame(sample=sample_id,model=name,groups=length(ngroup),
                      eligible_groups=sum(ngroup>10),nboot=object@options$parameter$nboot,
                      screened_pairs=dim(score)[3],significant_edges=sum(grid$significant),
                      total_significant_score=sum(grid$score[grid$significant]),
                      compute_sec=object@options$run.time),paste0(name,"_SUMMARY"))
  saveRDS(object,file.path(out,"objects",paste0(sample_id,"_",name,"_CellChat.rds")),compress="gzip")
}

# Keep the matrix-wide maximum when limiting the fit to the focused signaling genes.
required <- c("Il1b","Tnf","Il1r1","Il1rap","Tnfrsf1a","Tnfrsf1b","Il1rn","Il1r2")
max_gene <- rownames(base@data.signaling)[base@data.signaling@i[which.max(base@data.signaling@x)]+1L]
base@LR$LRsig <- focus
compact <- base
compact@data.signaling <- base@data.signaling[unique(c(required,max_gene)),,drop=FALSE]
result <- compute(compact, "triMean", 1000, focus)
result@data.signaling <- base@data.signaling
save_model(result, "focus_triMean")
say("ALL MODELS COMPLETE")
