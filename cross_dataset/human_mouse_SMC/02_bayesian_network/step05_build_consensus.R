#!/usr/bin/env Rscript

# Summarize saved fits only; no training, permutation filter or direction filter.
args <- commandArgs(TRUE)
out <- normalizePath(args[1],mustWork=TRUE)
suppressPackageStartupMessages(library(bnlearn))
suppressPackageStartupMessages(library(jsonlite))
cfg <- fromJSON(file.path(out,'inputs/config.json'))
genes <- cfg$genes
fits <- lapply(seq_len(100),function(i) {
  z <- readRDS(file.path(out,'results/observed',sprintf('fit_%05d.rds',i)))
  z$DAG
})
# Omitted optional arguments deliberately use installed native defaults:
# cpdag=TRUE, equal network weights, native automatic inclusion threshold.
strength <- custom.strength(fits, nodes=genes)
consensus <- averaged.network(strength)
saveRDS(strength,file.path(out,'results/native_custom_strength_cpdagTRUE.rds'))
saveRDS(consensus,file.path(out,'results/native_averaged_network.rds'))
ar <- arcs(consensus)
keys <- paste(ar[,1],ar[,2],sep='|')
reverse <- paste(ar[,2],ar[,1],sep='|') %in% keys
write.csv(ar,file.path(out,'tables/native_consensus_arcs_including_undirected_pairs.csv'),row.names=FALSE)
write.csv(strength,file.path(out,'tables/ALL_native_strength_rows.csv'),row.names=FALSE)
edges <- list()
for(i in seq_len(nrow(ar))) {
  from <- ar[i,1]; to <- ar[i,2]
  if(reverse[i] && match(from,genes)>match(to,genes)) next
  ix <- which(strength$from==from & strength$to==to)
  edges[[length(edges)+1L]] <- data.frame(from=from,to=to,
    edge_type=if(reverse[i]) 'undirected' else 'directed',
    strength=strength$strength[ix],direction=strength$direction[ix])
}
edges <- if(length(edges)) do.call(rbind,edges) else data.frame(
  from=character(),to=character(),edge_type=character(),strength=numeric(),direction=numeric())
write.csv(edges,file.path(out,'tables/consensus_edges.csv'),row.names=FALSE)
