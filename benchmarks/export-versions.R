source('benchmarks/session.R')
suppressPackageStartupMessages(library(conos,lib.loc=normalizePath(lib)))
installed <- installed.packages()
deps <- tools::package_dependencies('conos',db=installed,which=c('Depends','Imports','LinkingTo'),recursive=TRUE)[[1]]
names <- intersect(c('conos','conosPanel','Seurat','SeuratObject','testthat',deps),rownames(installed))
write.csv(installed[names,c('Package','Version','Built','LibPath')],file.path(out,'package-versions.csv'),row.names=FALSE)
