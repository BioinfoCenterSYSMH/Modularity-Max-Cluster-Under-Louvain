args <- commandArgs(TRUE)
.libPaths(c(normalizePath(args[1]),.libPaths()))
suppressPackageStartupMessages({library(MML);library(SeuratObject);library(Matrix)})
g <- readRDS("G:/SUN_work/MML_NormalFibro_timing_inputs_20261129/graphs/n001000_rep01.rds")
ref <- readRDS("D:/SUN/MML_engineering_20261202/validation1000/beta13/reference.rds")
obj <- CreateSeuratObject(Matrix(1,1,nrow(g),sparse=TRUE,dimnames=list("gene",rownames(g))))
obj[["RNA_snn"]] <- g
for (workers in c(1L,4L)) {
  actual <- MMLResults(EnumerateLouvain(obj,graph="RNA_snn",k=20L,weights="jaccard",r_max=Inf,
                      max_clusters=Inf,louvain_engine="simple",workers=workers))
  stopifnot(identical(actual[names(ref)],ref))
  cat(workers,"workers;",nrow(actual$scores),"partitions;",nrow(actual$intervals),"intervals; identical\n")
}
