library(MML)
local({
    bad <- function(x) stopifnot(inherits(try(force(x),silent=TRUE),"try-error"))
    g <- list(n=4L,i=c(1L,2L,3L,1L),j=c(2L,3L,4L,4L),type=rep(1L,4),
              values=1,overlap=1,k=1L)
    d <- tempfile("cp-budget-")
    cache <- Sys.getenv("MML_OPTIONAL_MEMORY_MIB",unset=NA_character_)
    ticks <- 0L
    limit <- function() {ticks <<- ticks+1L; Inf}
    x <- MMLCheckpointStart(g,d,workers=1L,max_clusters=Inf,split_points=c("1/3","1/2"),
                            stop_after=1L,storage="memory",memory_limit_mb=limit)
    stopifnot(x$committed==1L, ticks>=1L)
    bad(MMLResume(d,workers=2L,memory_limit_mb=0.001))
    bad(MMLResume(d,workers=1L,tile_mb=1e-9))
    stopifnot(MMLCheckpointStatus(d)$committed==1L)
    # The next limit holds one column but cannot fit the final multi-result tile.
    s <- MMLResume(d,workers=1L,stop_after=1L)
    stopifnot(s$committed==2L)
    e <- tryCatch(MMLResume(d,workers=1L,tile_mb=0.00035),error=conditionMessage)
    stopifnot(is.character(e),grepl("MML_TILE_LIMIT",e),MMLCheckpointStatus(d)$committed==2L)
    y <- MMLResume(d,workers=2L,storage="disk",output_dir=tempdir(),memory_limit_mb=limit)
    z <- MMLResume(d,workers=1L,storage="memory")
    saved <- readRDS(file.path(y$disk_dir,"raw-index.rds"))
    cols <- c("intervals","scores","recommendation","cluster_counts")
    stopifnot(identical(y[cols],z[cols]),
              identical(MMLReadPartitions(saved$membership),MMLReadPartitions(y$membership)),
              MMLCheckpointStatus(d)$committed==3L,
              identical(cache,Sys.getenv("MML_OPTIONAL_MEMORY_MIB",unset=NA_character_)))
    for(i in seq_along(z$membership))
        stopifnot(identical(y$membership[,i+1],z$membership[[i]]))
    # When every partition was rejected by the cap, there can be zero planned tiles.
    empty <- list(n=3L,i=integer(),j=integer(),type=integer(),values=numeric(),
                  overlap=numeric(),k=1L)
    p <- MMLCheckpointStart(empty,tempfile(),workers=1L,max_clusters=1,
                            storage="disk",output_dir=tempdir())
    stopifnot(nrow(p$intervals)==0,ncol(p$membership)==1L)
})
