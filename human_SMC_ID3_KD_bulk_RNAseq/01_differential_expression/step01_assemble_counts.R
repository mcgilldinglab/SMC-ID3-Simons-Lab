#!/usr/bin/env Rscript

s <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
here <- dirname(normalizePath(s,mustWork=TRUE))
root <- normalizePath(file.path(here,"../.."),mustWork=TRUE)
args <- commandArgs(trailingOnly=TRUE)
input <- if(length(args)) normalizePath(args[1],mustWork=TRUE) else file.path(root,"input_data/human_SMC_ID3_KD_bulk_RNAseq/source_inputs")
out <- file.path(here,"results");dir.create(out,recursive=TRUE,showWarnings=FALSE)
samples <- c("EC-C2_7","SMC-C2_8","SMC-C3_9","SMC-ID3_1_10","SMC-ID3_2_11","SMC-ID3_2_12")
parts <- lapply(samples,function(sample) {
 d <- read.delim(file.path(input,paste0(sample,"_counts.txt")),comment.char="#",check.names=FALSE)
 z <- d[,c(1,7)];names(z) <- c("Geneid",sample);z
})
d <- Reduce(function(x,y) merge(x,y,by="Geneid"),parts)
rownames(d) <- d$Geneid;d$Geneid <- NULL
count_matrix <- as.matrix(d[,samples])
meta <- data.frame(sample_id=samples,group=factor(c(rep("Control",3),rep("KD",3)),levels=c("Control","KD")),row.names=samples)
saveRDS(count_matrix,file.path(out,"count_table.rds"))
write.csv(meta,file.path(out,"sample_metadata.csv"),row.names=FALSE)
library(DESeq2)
dds <- DESeqDataSetFromMatrix(countData=count_matrix,colData=meta,design=~group)
dds <- dds[rowSums(counts(dds))>0,]
dds$group <- relevel(dds$group,ref="Control")
saveRDS(dds,file.path(out,"unfit_dds.rds"))
