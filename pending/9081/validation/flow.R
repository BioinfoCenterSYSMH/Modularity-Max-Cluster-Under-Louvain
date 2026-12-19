args <- commandArgs(TRUE)
.libPaths(c(normalizePath(args[1]),.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(SeuratObject);library(MML)})
g <- readRDS(args[2]); ids <- rownames(g)
x <- CreateSeuratObject(sparseMatrix(i=rep(1L,length(ids)),j=seq_along(ids),x=1,
                                      dimnames=list("placeholder",ids)))
x[["RNA_snn"]] <- g
ref <- readRDS(args[3])
z <- file.path(args[4],"flow")
dir.create(z,showWarnings=FALSE)
getrss <- getFromNamespace('mml_resources','MML')
change <- local({
    index <- 0L
    function() {
        index <<- index+1L
        getrss()$rss_mb+if(index %in% 4:6) 66 else 600
    }
})
run <- function(name,...){
    gc(verbose=FALSE)
    t0 <- proc.time()
    fit <- EnumerateLouvain(x,graph="RNA_snn",k=20L,weights="jaccard",
                            r_max=Inf,max_clusters=Inf,workers=4L,output_dir=z,...)
    tm <- (proc.time()-t0)[["elapsed"]]
    out <- MMLResults(fit)
    status <- list(phase=name,storage=out$settings$storage,
        workers=out$settings$workers,time=tm,selection=out$settings$memory_plan$selection,
        allocation=out$settings$search_plan$allocation)
    out$partitions <- MMLReadPartitions(out)
    keys <- c("partitions","intervals","scores","recommendation")
    status$match <- setNames(vapply(keys,function(k) identical(out[[k]],ref[[k]]),logical(1)),keys)
    stopifnot(all(status$match))
    jsonlite::write_json(status,file.path(z,paste0(name,".json")),auto_unbox=TRUE,pretty=TRUE,digits=12)
    print(status)
    status
}
a <- run("dynamic",storage="disk",memory_limit_mb=change)
stopifnot(any(a$allocation$tiles$used==1),any(a$allocation$tiles$used==4))
# Retry an intentionally overloaded single interval without skipping any endpoint.
b <- run("autotile",split_points=numeric(),tile_mb=4)
stopifnot(b$allocation$splits>0L)
records <- jsonlite::fromJSON(args[5])
history <- data.frame(storage=records$membership_storage,workers=records$actual_workers,
    elapsed=records$call_seconds,extra_mb=(records$peak_through_call-records$rss_before)/2^20)
c <- run("history",history=history)
win <- history[which.min(history$elapsed),]
stopifnot(c$workers==win$workers,c$storage==win$storage,c$selection=="measured")
