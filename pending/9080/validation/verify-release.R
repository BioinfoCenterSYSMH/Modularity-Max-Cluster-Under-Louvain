directory <- normalizePath("validation/zip-lib",mustWork=FALSE)
if (!dir.exists(directory)) dir.create(directory)
install.packages("downloads/MML_0.3.1.9080.zip",repos=NULL,type="win.binary",lib=directory)
.libPaths(c(directory,.libPaths()))
stopifnot(as.character(packageVersion("MML"))=="0.3.1.9080")
current <- getwd()
setwd(if(dir.exists("stage/MML/tests")) "stage/MML/tests" else "MML/tests")
scripts <- c("seurat-continuation.R","seurat-cap.R","seurat-engine.R","seurat-reference.R")
for (test in scripts) {
    source(test,local=new.env())
    cat("Passed",test,"\n")
}
setwd(current)
stopifnot(identical(normalizePath(find.package("MML")),normalizePath(file.path(directory,"MML"))))
if(nzchar(Sys.getenv("BLOOD_GRAPH"))) {
    suppressPackageStartupMessages({library(Seurat);library(Matrix)})
    g <- readRDS(Sys.getenv("BLOOD_GRAPH"))$g
    stopifnot(as.character(packageVersion("Seurat"))=="5.5.0",nrow(g)==406)
    measurements <- readRDS("validation/bl-5-reference.rds")
    canon <- function(x)match(x,unique(x))
    bounds <- measurements$intervals
    scratch <- tempfile()
    write.table(bounds,scratch,sep="\t",row.names=FALSE,quote=FALSE)
    ix <- system2(Sys.getenv("PYTHON","python"),c("validation/lookup.py",shQuote(scratch)),stdout=TRUE)
    stopifnot(length(ix)==50L)
    r <- (1:50)/10
    checks <- lapply(seq_along(r),function(index){
        z <- r[index]
        hit <- strsplit(ix[index]," ",fixed=TRUE)[[1]]
        stopifnot(hit[1] %in% names(measurements$partitions))
        set.seed(1L)
        native <- Seurat::FindClusters(g,algorithm=1L,resolution=z,modularity.fxn=1L,
            n.start=10L,n.iter=10L,random.seed=0L,group.singletons=TRUE,verbose=FALSE)[[1L]]
        exact <- measurements$partitions[[hit[1]]]
        data.frame(r=z,id=hit[1],identical=identical(canon(native),canon(exact)),endpoint=hit[2])
    })
    ans <- do.call(rbind,checks)
    write.table(ans,"validation/native.tsv",sep="\t",row.names=FALSE,quote=FALSE)
    print(table(ans$identical))
}
