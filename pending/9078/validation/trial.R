args <- commandArgs(TRUE)
lib <- normalizePath(args[1],winslash="/")
.libPaths(c(lib,.libPaths()))
suppressPackageStartupMessages({library(MML); library(Matrix); library(Seurat)})
data_dir <- "D:/SUN/MML_grid_challenge_20261212"
which <- args[2]
workers <- as.integer(args[3])
if (which=="nk") {
    z <- readRDS("D:/SUN/MML_review_20261212/nk/17_graph.rds")
    set.seed(42L)
    g <- FindNeighbors(z$pca,k.param=15L,nn.method="annoy",prune.SNN=1/15,verbose=FALSE)$snn
} else {
    file <- if(which=="chung") "Chung/frozen.rds" else "organoid/source.rds"
    g <- readRDS(file.path(data_dir,file))$g
}
upper <- if(which=="chung") "1/10" else if(which=="nk") "157/200" else "1/20"
queries <- if(which=="chung") c("1/100","1/20","1/10") else if(which=="nk") "157/200" else c("1/100","1/20")
obj <- CreateSeuratObject(Matrix(1,1,nrow(g),sparse=TRUE,dimnames=list("gene",rownames(g))))
obj[["RNA_snn"]] <- g
splits <- if(workers>1) "1/40" else character()
invisible(gc())
elapsed <- system.time({
 out <- MMLResults(EnumerateLouvain(obj,graph="RNA_snn",workers=workers,weights="jaccard",
     k=if(which=="nk")15L else 20L,r_max=upper,max_clusters=Inf,split_points=splits,
     louvain_engine="seurat",seurat.control=list(algorithm=1L,n.start=10L,n.iter=10L,
     random.seed=0L,resolution=queries,verbose=FALSE)))
})[["elapsed"]]
peak_bytes <- as.numeric(system2("D:/Python312/python.exe", c("-c",shQuote(sprintf(
    "import psutil;print(psutil.Process(%d).memory_info().peak_wset)", Sys.getpid()))), stdout=TRUE))
stopifnot(length(peak_bytes)==1L,peak_bytes>0)
fields <- c("partitions","intervals","scores","recommendation","raw","queries","query_idents")
stopifnot(all(fields %in% names(out)))
saveRDS(out[fields], paste0(args[4],".rds"),compress=FALSE)
canon <- function(v)match(v,unique(v))
qval <- function(x){a<-as.numeric(strsplit(x,"/",fixed=TRUE)[[1]]);a[1]/if(length(a)==1)1 else a[2]}
nat <- vapply(seq_along(queries),function(i){
   set.seed(1L)
   labs <- FindClusters(g,resolution=qval(queries[i]),algorithm=1L,modularity.fxn=1L,
       n.start=10L,n.iter=10L,random.seed=0L,group.singletons=TRUE,verbose=FALSE)[[1]]
   identical(canon(labs),canon(out$query_idents[[i+1L]]))
},logical(1))
jsonlite::write_json(list(version=as.character(packageVersion("MML")), dataset=which,n=nrow(g),
   r_max=upper,workers=workers,elapsed=elapsed,peak_working_set_bytes=peak_bytes,native_matches=nat,queries=queries,
   partitions=ncol(out$partitions)-1L,intervals=nrow(out$intervals),search=out$settings$search_plan,
   sha256=digest::digest(out[fields],algo="sha256")),paste0(args[4],".json"),auto_unbox=TRUE,digits=NA,pretty=TRUE)
