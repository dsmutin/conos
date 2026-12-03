source('benchmarks/session.R')
suppressPackageStartupMessages(library(conos, lib.loc=normalizePath(lib)))
obj <- readRDS(file.path(cache,'prepared.rds'))
samples <- obj$samples
labels <- obj$labels[names(obj$labels) %in% unlist(lapply(samples,getCellNames))]
stopifnot(length(labels)>2500L)
args <- commandArgs(trailingOnly=TRUE)
stage <- if(length(args)) args[[1]] else 'screen'
stopifnot(stage %in% c('screen','validate'))
# Reserve an outer 30% test split once. Expression remains visible in this
# transductive graph task, but no arm can use these labels for construction/tuning.
set.seed(20261203)
outer.test <- unlist(lapply(split(names(labels),labels),function(z)sample(z,max(1L,floor(.3*length(z))))),use.names=FALSE)
tuning <- setdiff(names(labels),outer.test)
write.csv(data.frame(cell=names(labels),label=unname(labels),split=ifelse(names(labels)%in%outer.test,'test','tune')),
          file.path(out,'evaluation-split.csv'),row.names=FALSE)
macroF1 <- function(truth,pred) {
  pred[is.na(pred)] <- '__unassigned__'
  lev <- sort(unique(truth))
  f1 <- vapply(lev,function(l) {
    tp<-sum(truth==l&pred==l); fp<-sum(truth!=l&pred==l); fn<-sum(truth==l&pred!=l)
    if(2*tp+fp+fn==0) NA_real_ else 2*tp/(2*tp+fp+fn)
  },numeric(1))
  list(mean=mean(f1),per_type=f1)
}
rankConsensus <- function(samples,n.odgenes,verbose) {
  gs <- lapply(samples,getOverdispersedGenes,n.odgenes)
  common <- Reduce(intersect,lapply(samples,getGenes))
  freq <- table(unlist(gs)); genes <- intersect(names(freq),common)
  ranks <- vapply(gs,function(z)match(genes,z,nomatch=length(z)+1L),integer(length(genes)))
  genes[order(-as.numeric(freq[genes]),rowMeans(ranks),genes)][seq_len(min(n.odgenes,length(genes)))]
}
ns <- asNamespace('conos')
original.genes <- get('commonOverdispersedGenes',ns)
original.scale <- get('rescaleSnnWeights',ns)
legacyScale <- function(weights,probs) {
  if(is.null(probs)||!length(weights)) return(weights)
  q<-stats::quantile(weights,probs=probs,names=FALSE)
  pmax(0,pmin(1,(weights-q[1])/pmax(1,diff(q))))
}
variants <- list(baseline=list(), snn_legacy=list(snn=TRUE), snn_fixed=list(snn=TRUE),
                 sample_center=list(common.centering=FALSE), rank_hvg=list(),
                 local_weight_1=list(k.self.weight=1))
if(stage=='validate') {
  selected <- readLines(file.path(out,'selected-arms.txt'))
  variants <- variants[intersect(names(variants),selected)]
}
seeds <- if(stage=='screen') c(11L,22L,33L) else c(44L,55L,66L)
results <- list(); details <- list()
evaluateGraph <- function(con,arm,seed,elapsed) {
  # The same reference cells for every arm within each seed.
  set.seed(seed)
  reference <- unlist(lapply(split(tuning,labels[tuning]),function(z)sample(z,max(1L,floor(.2*length(z))))),use.names=FALSE)
  query <- if(stage=='screen') setdiff(tuning,reference) else outer.test
  pred <- con$propagateLabels(labels=labels[reference],verbose=FALSE)
  no.mass <- rowSums(pred$label.distribution) <= 0
  pred$labels[rownames(pred$label.distribution)[no.mass]] <- NA_character_
  f1 <- macroF1(unname(labels[query]),unname(pred$labels[query]))
  cells <- igraph::V(con$graph)$name
  present <- intersect(query,cells)
  set.seed(seed)
  con$findCommunities(method=igraph::cluster_louvain,name='benchmark',verbose=FALSE)
  groups <- con$clusters$benchmark$groups
  # ARI is label permutation invariant; using a fixed clustering resolution
  # avoids optimizing clustering against the labels being evaluated.
  ari <- igraph::compare(as.integer(factor(labels[present])),as.integer(groups[present]),method='adjusted.rand')
  adj <- igraph::as_adjacency_matrix(con$graph,attr='weight')
  batch <- con$getDatasetPerCell()[rownames(adj)]
  within <- numeric(nrow(adj))
  for(b in unique(batch)) {
    ii<-which(batch==b); within[ii]<-Matrix::rowSums(adj[ii,ii,drop=FALSE])
  }
  strength<-Matrix::rowSums(adj)
  cross<-ifelse(strength>0,1-within/strength,0)
  # Batch mixing is a diagnostic only: BM and CB differ biologically.
  allannot <- intersect(if(stage=='screen') tuning else outer.test,rownames(adj))
  la <- adj[allannot,allannot,drop=FALSE]
  edge <- summary(la)
  same <- labels[allannot[edge$i]] == labels[allannot[edge$j]]
  purity <- sum(edge$x[same])/sum(edge$x)
  row <- data.frame(stage=stage,arm=arm,seed=seed,cells=length(cells),edges=igraph::ecount(con$graph),
    graph_seconds=elapsed,macro_f1=f1$mean,accuracy=mean(!is.na(pred$labels[query]) & pred$labels[query]==labels[query]),
    coverage=mean(!is.na(pred$labels[query])),ari=ari,annotated_edge_purity=purity,
    cross_batch_weight=mean(cross),components=igraph::components(con$graph)$no)
  d <- data.frame(stage=stage,arm=arm,seed=seed,cell_type=names(f1$per_type),f1=unname(f1$per_type))
  print(row)
  list(row=row,detail=d)
}
for(seed in seeds) for(arm in names(variants)) {
  assignInNamespace('commonOverdispersedGenes',if(arm=='rank_hvg')rankConsensus else original.genes,ns='conos')
  assignInNamespace('rescaleSnnWeights',if(arm=='snn_legacy')legacyScale else original.scale,ns='conos')
  set.seed(seed)
  con <- Conos$new(samples,n.cores=1)
  tm <- system.time(do.call(con$buildGraph,c(list(ncomps=40,n.odgenes=2000,verbose=FALSE),variants[[arm]])))[['elapsed']]
  ev <- evaluateGraph(con,arm,seed,tm)
  results[[length(results)+1L]]<-ev$row; details[[length(details)+1L]]<-ev$detail
  write.csv(do.call(rbind,results),file.path(out,paste0(stage,'-metrics.csv')),row.names=FALSE)
  write.csv(do.call(rbind,details),file.path(out,paste0(stage,'-per-type.csv')),row.names=FALSE)
  if(seed==seeds[[1]]) saveRDS(con,file.path(cache,paste0(stage,'-',arm,'.rds')))
  gc()
}
assignInNamespace('commonOverdispersedGenes',original.genes,ns='conos')
assignInNamespace('rescaleSnnWeights',original.scale,ns='conos')
if(stage=='screen') {
  m<-do.call(rbind,results)
  avg<-aggregate(macro_f1~arm,m,mean)
  # Keep the best tested quality arm plus baseline; the outer test stays unseen.
  alt<-avg[avg$arm!='baseline',]; best<-as.character(alt$arm[which.max(alt$macro_f1)])
  writeLines(unique(c('baseline',best)),file.path(out,'selected-arms.txt'))
  print(avg)
}
writeLines(capture.output(sessionInfo()),file.path(out,paste0(stage,'-sessionInfo.txt')))
