# Run once per installed package. Each case compares one and two workers,
# including newly inserted split points. The two package outputs are then
# compared in a fresh R process.
args <- commandArgs(TRUE)
.libPaths(c(normalizePath(args[1]),.libPaths()))
suppressPackageStartupMessages({library(MML);library(Matrix);library(SeuratObject)})
fields <- c("partitions","intervals","scores","recommendation","raw","queries","query_idents")
answers <- list()
for (trial in 1:12) {
  set.seed(trial)
  n <- 3L + trial %% 7L
  w <- matrix(sample(c(0,0,1,1,2,3,4), n*n, replace=TRUE),n)
  w[lower.tri(w,diag=TRUE)] <- 0
  w[1,2] <- 1L
  if(trial %% 4 == 0) w[,n] <- 0
  w <- w+t(w)
  cells <- paste0("c",seq_len(n))
  dimnames(w) <- list(cells,cells)
  x <- CreateSeuratObject(Matrix(1,1,n,sparse=TRUE,dimnames=list("a",cells)))
  x[["RNA_snn"]] <- as.Graph(as(Matrix(w,sparse=TRUE),"generalMatrix"))
  for (algo in 1:2) for (fx in 1:2) {
    cfg <- list(algorithm=algo,modularity.fxn=fx,n.start=1L+trial%%4L,n.iter=1L+trial%%3L,
                random.seed=trial-6L,group.singletons=(trial%%3!=0),verbose=FALSE,
                resolution=c("0","1/3","13/14","1","2"))
    run <- function(workers,splits) MMLResults(suppressMessages(EnumerateLouvain(x,"RNA_snn",
          workers=workers,split_points=splits,r_max=Inf,max_clusters=Inf,weights="stored",
          louvain_engine="seurat",seurat.control=cfg)))[fields]
    a <- run(1L,character())
    b <- run(2L,c("1/3","13/14"))
    stopifnot(identical(a,b))
    answers[[length(answers)+1L]] <- a
  }
}
saveRDS(answers,args[2])
