#!/usr/bin/env Rscript

# No consensus or edge filtering is performed by this training script.
args <- commandArgs(TRUE)
root <- normalizePath(args[1], mustWork=TRUE)
mode <- args[2]
suppressPackageStartupMessages(library(bnlearn))
suppressPackageStartupMessages(library(jsonlite))
cfg <- fromJSON(file.path(root, 'inputs/config.json'))
RNGkind('Mersenne-Twister', 'Inversion', 'Rejection')
stamp <- function() format(Sys.time(), '%Y-%m-%dT%H:%M:%SZ', tz='UTC')
atomic_rds <- function(obj, path) {
  part <- paste0(path, '.', Sys.getpid(), '.partial')
  saveRDS(obj, part, compress='gzip', version=3)
  if (!file.rename(part, path)) stop("Could not save ", path)
}
read_x <- function() {
  x <- read.csv(gzfile(file.path(root, 'inputs/expression.csv.gz')),
                row.names=1, check.names=FALSE)
  as.data.frame(scale(x, center=TRUE, scale=TRUE))
}
learn_one <- function(x, kind, i) {
  seed <- cfg$seed_base + i + if(kind=='permutation') cfg$permutation_seed_offset else 0L
  set.seed(seed)
  # Shuffle each gene independently. No row bootstrap, donor or batch alteration.
  xx <- if(kind=='permutation') as.data.frame(lapply(x, sample), check.names=FALSE) else x
  order <- sample(names(xx))
  native_start <- random.graph(order) # native ordered method; default prob=2/(p-1).
  start <- empty.graph(names(xx))
  arcs(start) <- arcs(native_start) # canonical node order; identical initial edges.
  t0 <- proc.time()[['elapsed']]
  # All HC and Gaussian BIC tuning parameters are the installed native defaults.
  # No blacklist/whitelist; no k multiplier, parent cap, or target-dependent rule.
  g <- hc(xx, start=start, score='bic-g')
  bic <- score(g, xx, type='bic-g')
  list(seed=seed, DAG=g, arcs=arcs(g), BIC=bic,
       seconds=unname(proc.time()[['elapsed']]-t0), finished=stamp())
}
if(mode=='prepare') {
  x <- read_x()
  atomic_rds(x, file.path(root, 'inputs/standardized_expression.rds'))
  quit(status=0)
}
x <- readRDS(file.path(root, 'inputs/standardized_expression.rds'))
if(mode=='worker') {
  kind <- args[3]; first <- as.integer(args[4]); last <- as.integer(args[5])

  tag <- sprintf("%s_%05d_%05d", kind, first, last)
  globalCallingHandlers(warning=function(w) cat(stamp(), conditionMessage(w), '\n',
    file=file.path(root,'logs',paste0(tag,'.warnings.txt')), append=TRUE))
  for(i in seq.int(first,last)) {
    path <- file.path(root,'results',kind,sprintf('fit_%05d.rds',i))
    z <- learn_one(x,kind,i)
    atomic_rds(z,path)
    cat(stamp(),cfg$dataset,kind,i,'edges',nrow(z$arcs),'seconds',z$seconds,'\n')
    flush.console()
  }
} else if(mode=='aggregate') {
  matrices <- list(); fits <- list(); gene_rows <- list()
  genes <- names(x); p <- length(genes)
  for(kind in c('observed','permutation')) {
    total <- if(kind=='observed') cfg$n_starts else cfg$n_permutations
    counts <- matrix(0L,p,p,dimnames=list(genes,genes))
    records <- vector('list',total)
    for(i in seq_len(total)) {
      path <- file.path(root,'results',kind,sprintf('fit_%05d.rds',i))
      z <- readRDS(path)
       a <- z$arcs
      if(nrow(a)>0) {
        ix <- cbind(match(a[,1],genes),match(a[,2],genes));counts[ix] <- counts[ix]+1L
      }
      records[[i]] <- data.frame(kind=kind,index=i,seed=z$seed,BIC=z$BIC,
        edges=nrow(a),seconds=z$seconds,finished=z$finished)
      if(kind=='observed') {
        inc <- tabulate(match(a[,2],genes),nbins=p)
        out <- tabulate(match(a[,1],genes),nbins=p)
        gene_rows[[i]] <- data.frame(start=i,gene=genes,indegree=inc,outdegree=out,
          root=inc==0 & out>0,isolated=inc==0 & out==0)
      }
    }
    matrices[[kind]] <- counts
    fits[[kind]] <- do.call(rbind,records)
    t <- expand.grid(from=genes,to=genes,stringsAsFactors=FALSE)
    t$count_directed <- as.vector(counts)
    t$frequency_directed <- as.vector(counts)/total
    t$count_either_direction <- as.vector(counts+t(counts))
    t$frequency_either_direction <- t$count_either_direction/total
    write.csv(t[t$from!=t$to,],file.path(root,'tables',paste0('ALL_',kind,'_edge_frequencies_UNFILTERED.csv')),row.names=FALSE)
    write.csv(fits[[kind]],file.path(root,'tables',paste0('ALL_',kind,'_fit_statistics.csv')),row.names=FALSE)
  }
  write.csv(do.call(rbind,gene_rows),file.path(root,'tables/ALL_genes_observed_graph_metrics.csv'),row.names=FALSE)
  atomic_rds(matrices,file.path(root,'results/raw_edge_counts_UNFILTERED.rds'))
} else stop('Unknown mode: ',mode)
