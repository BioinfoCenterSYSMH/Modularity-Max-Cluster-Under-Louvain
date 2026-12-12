# An analytic cap test with 203 independent pairs and distinct thresholds.
.libPaths(c(normalizePath(Sys.getenv("MML9079_LIB","lib"),mustWork=FALSE),.libPaths()))
suppressPackageStartupMessages({library(MML);library(Matrix);library(SeuratObject)})
cells<-paste0("v",1:406)
g<-sparseMatrix(i=seq(1,405,2),j=seq(2,406,2),x=1:203,
    dims=c(406,406),dimnames=list(cells,cells))
obj<-CreateSeuratObject(Matrix(1,1,406,sparse=TRUE,dimnames=list("gene",cells)))
obj[["RNA_snn"]]<-as.Graph(g+t(g))
run<-function(keep) {
    timer<-system.time({
        z<-MMLResults(EnumerateLouvain(obj,graph="RNA_snn",weights="stored",
            max_clusters=101,workers=1L,r_max=Inf,split_points=numeric(),
            louvain_engine="seurat",seurat.control=list(keep.raw=keep,verbose=FALSE,
                 resolution=c("0","405","406","41411","41412"))))
    })
    list(fit=z,seconds=timer[["elapsed"]])
}
z<-lapply(c(TRUE,FALSE,FALSE,TRUE),run)
ref<-z[[1]]$fit
ref$queries$raw_partition[]<-NA_character_
fields<-c("partitions","intervals","scores","recommendation","queries","query_idents")
for (item in z) {
    fit<-item$fit
    fit$queries$raw_partition[]<-NA_character_
    stopifnot(identical(ref[fields],fit[fields]))
}
stopifnot(identical(ref$queries$status,c("filtered_max_clusters","filtered_max_clusters",
    "ok","ok","filtered_max_clusters")),nrow(ref$intervals)==101L,
    ref$intervals$lower[1]=="406",ref$intervals$lower_closed[1],
    tail(ref$intervals$upper,1)=="41412",!tail(ref$intervals$upper_closed,1))
s<-z[[2]]$fit$settings$search_plan
stopifnot(identical(s$certified_exclusions$lower,c("0","41412")),
          identical(s$certified_exclusions$upper,c("406","Inf")))
jsonlite::write_json(list(type="constructed 203-pair graph, weights 1 to 203, 406 vertices",
  complete_final_match=TRUE, intervals=nrow(ref$intervals), cap=101L,
  keep_raw=c(TRUE,FALSE,FALSE,TRUE),wall_seconds=vapply(z,function(t)t$seconds,numeric(1)),
  complete=z[[1]]$fit$settings$search_plan,final_only=s),
  "validation/matching.json",pretty=TRUE,auto_unbox=TRUE,digits=NA)
