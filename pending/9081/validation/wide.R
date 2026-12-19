args <- commandArgs(TRUE)
stopifnot(length(args)==4L)
lib <- normalizePath(args[1],winslash="/",mustWork=TRUE)
version <- args[2]
d <- normalizePath(args[3],winslash="/",mustWork=TRUE)
limit <- as.numeric(args[4])
.libPaths(c(lib,.libPaths()))
options(warn=1,digits=17)
suppressPackageStartupMessages({library(Matrix);library(SeuratObject);library(MML)})
stopifnot(as.character(packageVersion("MML"))==version,
          normalizePath(find.package("MML"),winslash="/")==file.path(lib,"MML"),
          all(Sys.getenv(c("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"))=="1"))
put <- function(x,name) jsonlite::write_json(x,file.path(d,name),auto_unbox=TRUE,pretty=TRUE,digits=NA)
n <- 12000L
j <- seq_len(n/2L)
ids <- sprintf("c%05d",seq_len(n))
u <- 2L*j-1L; v <- u+1L
g <- sparseMatrix(i=c(u,v),j=c(v,u),x=as.double(c(j,j)),dims=c(n,n),dimnames=list(ids,ids))
stopifnot(nnzero(g)==n,isSymmetric(g),identical(as.numeric(rowSums(g)),as.double(rep(j,each=2))))
obj <- CreateSeuratObject(sparseMatrix(i=rep(1L,n),j=seq_len(n),x=1,
                                       dimnames=list("placeholder",ids)))
obj[["RNA_snn"]] <- SeuratObject::as.Graph(g)
params <- list(object=obj,graph="RNA_snn",weights="stored",split_points="auto",workers=1L,
               louvain_engine="simple",r_max=Inf,max_clusters=Inf)
if (is.finite(limit)) {
    params$memory_limit_mb <- limit
    params$output_dir <- file.path(d,"out")
}
put(list(n=n,edges=length(j),weights="stored",input_sha=digest::digest(g,algo="sha256",serializeVersion=2L),
         version=version,pid=Sys.getpid(),R=R.version.string,limit=as.character(limit),
         dll=digest::digest(file=getLoadedDLLs()[["MML"]][["path"]],algo="sha256")),"input.json")
invisible(gc())
start <- ps::ps_memory_info()
t0 <- proc.time()
fit <- do.call(EnumerateLouvain,params)
tm <- proc.time()-t0
end <- ps::ps_memory_info()
r <- MMLResults(fit)
disk <- inherits(r$partitions,"MMLDiskPartitions")
alloc <- r$settings$search_plan$allocation
put(list(call_s=tm[["elapsed"]],cpu_s=sum(tm[1:2]),peak_through_call_MiB=end[["peak_wset"]]/2^20,
         resident_before_MiB=start[["rss"]]/2^20,resident_after_MiB=end[["rss"]]/2^20,
         actual_workers=r$settings$workers,mode=if(disk)"disk" else "memory",
         bytes=if(disk) file.size(r$partitions$file) else 4*n*nrow(r$scores),
         partitions=nrow(r$scores),intervals=nrow(r$intervals),
         tile_count=if(is.null(alloc$tiles)) 0L else nrow(alloc$tiles),
         max_cluster_count=max(r$scores$n_clusters)),"call.json")
stopifnot(nrow(r$scores)==6001L,nrow(r$intervals)==6001L,max(r$scores$n_clusters)==n,
          identical(r$settings$vertex_order,ids),r$settings$workers==1L,
          disk==is.finite(limit))
if (!is.null(alloc)) put(alloc,"allocation.json")
saveRDS(r,file.path(d,"fit.rds"),version=2L,compress=FALSE)
cat("RESULT SAVED\n")
