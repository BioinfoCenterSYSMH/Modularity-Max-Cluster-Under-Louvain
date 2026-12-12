args <- commandArgs(TRUE)
old <- args[1]=="old"
lib <- if (old) Sys.getenv("MML9078_LIB","../9078/lib") else Sys.getenv("MML9079_LIB","lib")
.libPaths(c(normalizePath(lib),.libPaths()))
suppressPackageStartupMessages({library(MML);library(Seurat)})
source("validation/graph.R")
stopifnot(as.character(packageVersion("MML"))==if(old) "0.3.1.9078" else "0.3.1.9079")
upper <- as.numeric(args[2])
cap <- as.numeric(args[3])
raw <- args[4]=="raw"
tag <- args[5]
starts <- as.integer(args[6])
queries <- if(length(args)>6) c("0","4/5","6","8","500","99999") else 0.8
cfg <- list(algorithm=1L,modularity.fxn=1L,n.start=starts,n.iter=10L,random.seed=0L,
            group.singletons=TRUE,verbose=FALSE,resolution=queries)
if (!old) cfg$keep.raw <- raw
invisible(gc())
timing <- system.time({
    result <- MMLResults(EnumerateLouvain(obj,graph="RNA_snn",weights="jaccard",
        k=20L,workers=1L,split_points=numeric(),r_max=upper,max_clusters=cap,
        louvain_engine="seurat",seurat.control=cfg))
})
time <- timing[["elapsed"]]
peak <- as.numeric(system2(Sys.getenv("PYTHON","python"), c("-c",shQuote(sprintf(
    "import psutil;print(psutil.Process(%d).memory_info().peak_wset)", Sys.getpid()))), stdout=TRUE))
fields <- c("partitions","intervals","scores","recommendation","queries","query_idents")
if(raw)fields<-c(fields,"raw")
saveRDS(result,paste0("validation/",tag,".rds"))
summary <- list(version=as.character(packageVersion("MML")),n=n,workers=1L,upper=args[2],cap=args[3],
    keep_raw=raw,n_start=starts,seconds=time,cpu_seconds=sum(timing[c("user.self","sys.self")]),
    peak_bytes=peak,bytes=as.numeric(object.size(result)),
    partitions=nrow(result$scores),intervals=nrow(result$intervals),raw_labelings=ncol(result$raw$partitions)-1L,
    query_status=result$queries$status,plan=result$settings$search_plan,
    digest=digest::digest(result[fields],algo="sha256"))
jsonlite::write_json(summary,paste0("validation/",tag,".json"),pretty=TRUE,auto_unbox=TRUE,digits=NA)
cat(tag,time,peak,summary$partitions,summary$intervals,summary$digest,"\n")
