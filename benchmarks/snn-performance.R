source('benchmarks/session.R')
kernels <- new.env(parent=globalenv())
sys.source('R/snn.R', envir=kernels)
set.seed(20261203)
res <- list()
for(n in c(1000L,3000L,6000L)) {
  makeK <- function(n,k) {
    x<-Matrix::sparseMatrix(i=rep(seq_len(n),each=k),j=sample.int(n,n*k,replace=TRUE),x=1,dims=c(n,n))
    x@x[]<-1; x
  }
  edges<-makeK(n,15L); a<-makeK(n,10L); b<-makeK(n,10L)
  m1<-cbind(edges,t(a)); m2<-rbind(b,edges)
  dense <- function() ((m1%*%m2)*edges)/pmax(outer(rowSums(m1),colSums(m2),pmin),1)
  sparse <- function() kernels$sharedNeighborOverlap(m1,m2,edges)
  x<-dense(); y<-sparse()
  stopifnot(isTRUE(all.equal(x,y,tolerance=1e-14)))
  for(method in c('dense','sparse')) {
    f<-get(method)
    times<-numeric(5)
    memfile<-tempfile()
    Rprofmem(memfile); invisible(f()); Rprofmem(NULL)
    mem<-readLines(memfile); unlink(memfile)
    allocations<-suppressWarnings(as.numeric(sub(' .*','',mem)))
    for(i in 1:5) {gc(); times[i]<-system.time(invisible(f()))[['elapsed']]}
    res[[length(res)+1L]]<-data.frame(n=n,method=method,median_seconds=median(times),
      allocated_mb=sum(allocations,na.rm=TRUE)/1024^2,max_allocation_mb=max(allocations,na.rm=TRUE)/1024^2)
  }
}
result<-do.call(rbind,res)
write.csv(result,file.path(out,'snn-performance.csv'),row.names=FALSE)
print(result)
