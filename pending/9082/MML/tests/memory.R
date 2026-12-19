library(MML)
local({
    obj <- function(w) {
        axis <- paste0("C",seq_len(nrow(w)))
        dimnames(w) <- list(axis,axis)
        x <- SeuratObject::CreateSeuratObject(matrix(1,1,nrow(w),dimnames=list("gene",axis)))
        x[["RNA_snn"]] <- SeuratObject::as.Graph(as(Matrix::Matrix(w,sparse=TRUE),"generalMatrix"))
        x
    }
    w <- matrix(0,4,4)
    w[cbind(c(1,2,2,3),c(2,3,4,4))] <- c(5,8,7,7)
    x <- obj(w+t(w))
    err <- try(EnumerateLouvain(x,memory_limit_mb=1),silent=TRUE)
    stopifnot(inherits(err,"try-error"),grepl("memory preflight",err))
    stopifnot(MMLMemoryPlan(x)$edges==4)
    test <- function(x,ctl=NULL,cap=Inf,hi=Inf,pts=c("1/2","9/8","45/17"),...) {
        f <- function(mode,t,...) MMLResults(suppressMessages(
            EnumerateLouvain(x,weights="stored",workers=t,storage=mode,output_dir=tempdir(),
               split_points=pts,r_max=hi,max_clusters=cap,louvain_engine=if(is.null(ctl))"simple" else "seurat",
               seurat.control=ctl,...)))
        a <- f("memory",1L)
        b <- f("disk",2L,...)
        compare <- c("intervals","scores","recommendation","queries","query_idents")
        for(k in compare) if(!identical(a[[k]],b[[k]])){
            print(list(key=k,ctl=ctl,diff=all.equal(a[[k]],b[[k]]),a=a[[k]],b=b[[k]]))
            stop(k)
        }
        stopifnot(identical(MMLReadPartitions(b),a$partitions),
                  identical(MMLReadPartitions(readRDS(b$settings$index)),a$partitions))
        if(!is.null(a$raw)) stopifnot(identical(MMLReadPartitions(b,raw=TRUE),a$raw$partitions),
                                      identical(a$raw$intervals,b$raw$intervals))
        b
    }
    q <- c("101","9/8","0","1/2","1.125","3","1")
    for(alg in c(1L,2L,4L)){
        ctl <- list(algorithm=alg,resolution=q,n.start=2L,n.iter=2L,verbose=FALSE)
        test(x,ctl,hi=3)
        ctl$group.singletons <- FALSE
        test(x,ctl,cap=1)
        if(alg!=4L){
            ctl$keep.raw <- FALSE
            ctl$modularity.fxn <- 2L
            test(x,ctl,cap=2)
        }
        ctl$resolution <- NULL
        test(x,c(ctl,list(resolution=NULL)),hi=0)
    }
    test(x)
    test(x,cap=1)
    test(x,hi=0)
    test(obj(diag(4)),cap=1)
    test(obj(diag(4)),list(algorithm=1L,resolution=NULL))
    # Trigger guarded subdivision, with all boundaries in the same original window.
    b <- test(x,pts=numeric(),tile_mb=.001)
    alloc <- b$settings$search_plan$allocation
    stopifnot(alloc$splits>0L,alloc$retries==alloc$splits,alloc$retry_seconds>=0)
    s <- MMLResults(suppressMessages(EnumerateLouvain(x,weights="stored",
            tile_mb=.002,output_dir=tempdir(),workers=1L)))
    stopifnot(s$settings$storage=="disk",identical(s$intervals,b$intervals))
    hist <- data.frame(storage=c("memory","disk","memory"),workers=1L,
                       elapsed=c(4,2,1),extra_mb=c(3,2,1e8))
    z <- MMLMemoryPlan(x,history=hist,memory_limit_mb=2048)
    stopifnot(z$selection=="measured",z$storage=="disk")
    # The cap tightens for one tile, then recovers before the next one.
    sys <- getFromNamespace("mml_resources","MML")
    if(sys()$cores>=2L && sys()$available_mb>256){
        tick <- 0L
        change <- function(){
            tick <<- tick+1L
            sys()$rss_mb+if(tick==4L) 16.5 else 256
        }
        d <- test(x,memory_limit_mb=change)
        log <- d$settings$search_plan$allocation$tiles
        stopifnot(all(log$allowed[1:3]==c(2L,1L,2L)))
    }
    invisible(NULL)
})
