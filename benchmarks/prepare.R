source('benchmarks/session.R')
set.seed(20261203)
stopifnot(length(panel)==4L, all(vapply(panel,ncol,integer(1))==3000L))
cells <- unlist(lapply(panel,colnames), use.names=FALSE)
stopifnot(!anyDuplicated(cells), all(vapply(panel,function(x)all(is.finite(x@x)&x@x>=0),logical(1))))
ann <- read.table('inst/extdata/cellannot.txt', sep='\t', stringsAsFactors=FALSE)
labels <- setNames(ann[[2]], ann[[1]])
stopifnot(all(names(labels) %in% cells))
write.csv(data.frame(sample=names(panel),genes=vapply(panel,nrow,integer(1)),
                     cells=vapply(panel,ncol,integer(1)),
                     annotated=vapply(panel,function(x)sum(colnames(x)%in%names(labels)),integer(1))),
          file.path(out,'data-inventory.csv'),row.names=FALSE)
# The raw panel includes cells already selected by the authors. Keep the same QC
# threshold in all arms; no embedding calculation during preprocessing.
pre <- lapply(panel, function(cm) pagoda2::basicP2proc(cm, n.cores=1,
  min.cells.per.gene=0, n.odgenes=2000, nPcs=40, get.largevis=FALSE,
  get.tsne=FALSE, make.geneknn=FALSE))
saveRDS(list(samples=pre, labels=labels, seed=20261203), file.path(cache,'prepared.rds'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
