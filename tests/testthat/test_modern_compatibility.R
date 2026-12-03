test_that('SNN supports scalar, vector and disabled quantile settings', {
  con <- Conos$new(small_panel.preprocessed, n.cores=1)
  for (q in list(0.9, c(0.1,0.9), NULL, NA_real_)) {
    suppressWarnings(con$buildGraph(ncomps=25, snn=TRUE, snn.quantile=q))
    expect_gt(igraph::vcount(con$graph), 0)
    expect_true(all(is.finite(igraph::E(con$graph)$weight)))
  }
  for (q in list(c(0.1,NA), c(0.1,0.5,0.9), numeric(), -0.1, Inf)) {
    expect_error(con$buildGraph(snn.quantile=q), 'snn.quantile')
  }
})

test_that('SNN scaling reaches the documented quantile endpoints', {
  w <- seq(0, 0.8, length.out=9)
  expect_equal(conos:::rescaleSnnWeights(w, c(0,1)), seq(0,1,length.out=9))
  expect_equal(conos:::rescaleSnnWeights(rep(0,3), c(0.1,0.9)), rep(0,3))
  expect_equal(conos:::rescaleSnnWeights(rep(0.5,3), c(0.1,0.9)), rep(1,3))
  expect_length(conos:::rescaleSnnWeights(numeric(), c(0.1,0.9)), 0)
})

test_that('sparse SNN agrees with the historical dense formula', {
  set.seed(42)
  for (dims in list(c(8,11,6),c(5,5,5))) {
    m1 <- abs(Matrix::rsparsematrix(dims[1],dims[2],density=.3))>0
    m2 <- abs(Matrix::rsparsematrix(dims[2],dims[3],density=.3))>0
    mask <- abs(Matrix::rsparsematrix(dims[1],dims[3],density=.5))>0
    m1 <- m1*1; m2 <- m2*1; mask <- mask*1
    dense <- ((m1%*%m2)*mask)/pmax(outer(Matrix::rowSums(m1),Matrix::colSums(m2),pmin),1)
    actual <- conos:::sharedNeighborOverlap(m1,m2,mask)
    expect_equal(as.matrix(actual),as.matrix(dense),tolerance=1e-14)
  }
})

test_that('plotGraph accepts a normal matrix embedding', {
  con <- Conos$new(small_panel.preprocessed,n.cores=1)
  cells <- unname(unlist(lapply(con$samples,getCellNames)))
  embedding <- matrix(seq_len(length(cells)*2),ncol=2,dimnames=list(cells,NULL))
  expect_s3_class(con$plotGraph(embedding=embedding,color.by='sample'),'ggplot')
})

test_that('Seurat v5 split assays are read without changing their layers', {
  skip_if_not_installed('Seurat', minimum_version='5.0.0')
  set.seed(42)
  counts <- matrix(rpois(12*20,3),nrow=12,
                   dimnames=list(paste0('g',1:12),paste0('c',1:20)))
  so <- Seurat::CreateSeuratObject(counts)
  so <- Seurat::NormalizeData(so,verbose=FALSE)
  normalized <- Seurat::GetAssayData(so,layer='data')
  so$celltype <- rep(c('A','B'),each=10)
  so[['RNA']] <- split(so[['RNA']], f=so$celltype)
  layers <- SeuratObject::Layers(so[['RNA']])
  expect_equal(as.matrix(getRawCountMatrix(so)),counts)
  expect_equal(getCountMatrix(so),normalized)
  expect_equal(unname(getGeneExpression(so,'g1')),unname(normalized['g1',]))
  expect_equal(as.character(getClustering(so,'celltype')),as.character(so$celltype))
  expect_named(getClustering(so,'celltype'),colnames(so))
  expect_equal(SeuratObject::Layers(so[['RNA']]),layers)
  so <- Seurat::ScaleData(so,verbose=FALSE)
  expect_equal(getCountMatrix(so),SeuratObject::LayerData(so[['RNA']],layer='scale.data'))
})
