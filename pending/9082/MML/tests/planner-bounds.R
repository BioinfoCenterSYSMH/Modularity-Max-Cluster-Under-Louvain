library(MML)
local({
    api <- asNamespace("MML")
    bad <- function(expr,pattern) {
        err <- tryCatch({force(expr);""},error=conditionMessage)
        stopifnot(grepl(pattern,err))
    }
    # A zero-width request is a point. The finite estimate never expands
    # the search or bounds the number of actual output columns.
    g <- list(n=20000L,i=integer(773743))
    stopifnot(api$mml_columns(20000,773743,TRUE,"1")==1100,
              api$mml_columns(20000,773743,TRUE,"Inf")==100000,
              api$mml_columns(20000,773743,TRUE,"0")==1,
              api$mml_columns(20000,773743,TRUE,"1/2")==905,
              api$mml_columns(20000,773743,FALSE,"1")==160000)
    bad(MMLMemoryPlan(g,r_max="1/0"),"positive|denominator|zero")
    bad(MMLMemoryPlan(g,r_max="1e9999999"),"exponent")
    bad(MMLMemoryPlan(g,memory_limit_mb=matrix(1)),"positive")
    g <- list(n=3L,i=1:2)
    hist <- data.frame(storage=c("disk","memory"),workers=1L,
                        extra_mb=c(5,6),elapsed=c(1,4),r_max=c("2/4","1"))
    stopifnot(MMLMemoryPlan(g,history=hist,r_max=1)$storage=="memory",
              MMLMemoryPlan(g,history=hist,r_max=.5)$storage=="disk",
              MMLMemoryPlan(g,history=hist)$selection=="estimate")
    hist$elapsed[2] <- NaN
    bad(MMLMemoryPlan(g,history=hist),"comparable")
    # The right endpoint is a distinct partition. One column at a time
    # suffices, even though no midpoint separates the endpoint from its left.
    axis <- c("u","v")
    x <- SeuratObject::CreateSeuratObject(Matrix::sparseMatrix(i=c(1,1),j=1:2,x=1,
             dimnames=list("gene",axis)))
    x[["RNA_snn"]] <- SeuratObject::as.Graph(Matrix::sparseMatrix(i=1:2,j=2:1,
                          x=c(1,1),dimnames=list(axis,axis)))
    run <- function(mode,...) MMLResults(suppressMessages(EnumerateLouvain(x,
         r_max=2,workers=1L,max_clusters=Inf,weights="stored",split_points=numeric(),
         storage=mode,output_dir=tempdir(),...)))
    ref <- run("memory")
    disk <- run("auto",tile_mb=.00035)
    stopifnot(identical(MMLReadPartitions(disk),ref$partitions),
              identical(disk$intervals,ref$intervals),nrow(disk$scores)==2L,
              disk$settings$search_plan$allocation$splits==1L,
              identical(disk$intervals$lower,c("0","2")))
    bad(MMLReadPartitions(disk,memory_limit_mb=.001),"read preflight")
    # Force loss of the budget after the first completed tile. The caller's
    # existing files and completed result remain readable.
    d <- tempfile(); dir.create(d)
    keep <- file.path(d,"membership.bin")
    writeBin(as.raw(7),keep)
    tick <- 0
    limit <- function(){tick <<- tick+1; if(tick>=4L) .001 else Inf}
    bad(suppressMessages(EnumerateLouvain(x,r_max=3,split_points=1,weights="stored",
          workers=1L,storage="disk",output_dir=d,memory_limit_mb=limit)),"preflight")
    stopifnot(identical(list.files(d,recursive=TRUE),"membership.bin"),
              identical(readBin(keep,"raw",1L),as.raw(7)),
              identical(MMLReadPartitions(disk),ref$partitions))
})
