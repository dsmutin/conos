source('benchmarks/session.R')
suppressPackageStartupMessages(library(conos,lib.loc=normalizePath(lib)))
# Evaluate the original R6 class in the current package namespace so the
# diagnostics isolate its R condition bugs, without rebuilding unchanged C++.
original <- system2('git',c('show','e656464d7063550340647f11230ce066cddf3868:R/conclass.R'),stdout=TRUE)
legacy <- new.env(parent=asNamespace('conos'))
eval(parse(text=original), envir=legacy)
con <- legacy$Conos$new(small_panel.preprocessed,n.cores=1)
tryCatch(con$buildGraph(ncomps=25,snn=TRUE),error=function(e)cat('Original SNN:',conditionMessage(e),'\n'))
cells <- unname(unlist(lapply(con$samples,getCellNames)))
emb <- matrix(seq_len(length(cells)*2),ncol=2,dimnames=list(cells,NULL))
tryCatch(con$plotGraph(embedding=emb,color.by='sample'),error=function(e)cat('Original embedding:',conditionMessage(e),'\n'))
