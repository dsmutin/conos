source('benchmarks/session.R')
suppressPackageStartupMessages(library(conos,lib.loc=normalizePath(lib)))
con <- readRDS(file.path(cache,'screen-baseline.rds'))
obj <- readRDS(file.path(cache,'prepared.rds'))
set.seed(11)
con$findCommunities(name='leiden',verbose=FALSE)
con$embedGraph(method='largeVis',sgd_batches=1e7,seed=11,verbose=FALSE)
stopifnot(nrow(con$embedding)==12000L,all(is.finite(con$embedding)))
saveRDS(con,file.path(cache,'demo.rds'))
p <- cowplot::plot_grid(
  con$plotGraph(color.by='sample')+ggplot2::ggtitle('Sample'),
  con$plotGraph(clustering='leiden')+ggplot2::ggtitle('Leiden clusters'),
  con$plotGraph(groups=as.factor(obj$labels),subset=names(obj$labels))+ggplot2::ggtitle('Author labels: BM1 only'),nrow=1)
ggplot2::ggsave(file.path(out,'conos-panel-demo.pdf'),p,width=19,height=6,device="pdf")
write.csv(data.frame(cell=rownames(con$embedding),x=con$embedding[,1],y=con$embedding[,2], sample=as.character(con$getDatasetPerCell()[rownames(con$embedding)]), cluster=as.character(con$clusters$leiden$groups[rownames(con$embedding)]), label=unname(obj$labels[rownames(con$embedding)])),
          file.path(out,'demo-coordinates.csv'),row.names=FALSE)
cat('Full-panel demo: cells=',igraph::vcount(con$graph),' edges=',igraph::ecount(con$graph),
    ' Leiden clusters=',nlevels(con$clusters$leiden$groups),'\n',sep='')
