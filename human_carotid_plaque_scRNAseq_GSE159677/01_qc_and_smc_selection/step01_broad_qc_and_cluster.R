#!/usr/bin/env Rscript

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
script_dir <- dirname(normalizePath(script_file, mustWork=TRUE))
package_root <- normalizePath(file.path(script_dir, "../.."), mustWork=TRUE)
input_dir <- file.path(package_root, "input_data", "human_carotid_plaque_scRNAseq_GSE159677", "source_inputs")
out <- file.path(script_dir,"results/broad")
for (p in c("results","logs")) dir.create(file.path(out,p),recursive=TRUE,showWarnings=FALSE)
suppressPackageStartupMessages(library(Seurat));suppressPackageStartupMessages(library(Matrix))
set.seed(0);options(future.globals.maxSize=24*1024^3)
logfile <- file(file.path(out,'logs/01_broad_run.log'),'wt')
sink(logfile,split=TRUE);sink(logfile,type='message')
on.exit <- NULL
objects <- list(); qc <- list()
for (i in 0:5) {
  gsm <- paste0('GSM',4837523+i)
  x <- Read10X(file.path(input_dir,'sample_matrices',gsm))
  colnames(x)<-paste0(gsm,':',colnames(x))
  s <- CreateSeuratObject(x,min.cells=0,min.features=0,project='Huang_reconstruction')
  s$sample_id<-gsm;s$donor<-paste0('P',i%/%2+1);s$condition<-if(i%%2==0)'AC' else 'PA'
  s$percent.mt<-PercentageFeatureSet(s,pattern='^MT-')
  keep<-s$nFeature_RNA>=200 & s$nFeature_RNA<=4000 & s$percent.mt<=10
  qc[[gsm]]<-data.frame(cell_id=colnames(s),s[[]],retained=keep)
  objects[[gsm]]<-subset(s,cells=colnames(s)[keep])
  message(gsm,' ',ncol(s),' -> ',sum(keep))
}
qc<-do.call(rbind,qc);write.csv(qc,file.path(out,'results/ALL_input_cell_QC.csv'),row.names=FALSE)
s<-merge(objects[[1]],y=objects[-1],merge.data=FALSE);s<-JoinLayers(s)
rm(objects);gc()
s<-NormalizeData(s,normalization.method='LogNormalize',scale.factor=10000,verbose=FALSE)
s<-FindVariableFeatures(s,selection.method='vst',nfeatures=2000,verbose=FALSE)
s<-ScaleData(s,features=VariableFeatures(s),verbose=FALSE)
s<-RunPCA(s,features=VariableFeatures(s),npcs=20,seed.use=0,verbose=FALSE)
s<-FindNeighbors(s,dims=1:20,k.param=20,verbose=FALSE)
s<-FindClusters(s,resolution=.2,algorithm=1,random.seed=0,verbose=FALSE)
s$broad_cluster<-paste0('B',as.character(Idents(s)));Idents(s)<-'broad_cluster'
# All-cell UMAP for Figure S1A/B.
future::plan("sequential")
s <- RunUMAP(
  s, reduction = "pca", dims = 1:20, umap.method = "uwot",
  n.neighbors = 30L, min.dist = 0.3, metric = "cosine",
  seed.use = 42L, reduction.name = "umap", verbose = FALSE
)
saveRDS(s,file.path(out,'results/broad_Seurat5_reconstruction.rds'))
xy <- Embeddings(s, "umap")
write.csv(
  data.frame(cell_id = colnames(s), s[[]], UMAP_1 = xy[, 1], UMAP_2 = xy[, 2]),
  file.path(out, "results/broad_cell_metadata_umap.csv"), row.names = FALSE
)
write.csv(data.frame(gene=VariableFeatures(s)),file.path(out,'results/broad_HVG2000.csv'),row.names=FALSE)

sink(type='message');sink();close(logfile)
