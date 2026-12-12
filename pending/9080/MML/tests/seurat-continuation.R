library(MML)
# A weighted cycle of dense blocks plus two isolates. Stored binary
# fractions give an exactly encodable graph with several coarse levels.
n <- 66L
ids <- 0:63
w <- matrix(0,n,n)
for (b in c(2,4,8,16,32)) w[1:64,1:64] <- w[1:64,1:64] +
    outer(ids%/%b,ids%/%b,"==")/b
w[cbind(ids+1L,(ids+1L)%%64L+1L)] <- w[cbind(ids+1L,(ids+1L)%%64L+1L)]+1/64
w <- (w+t(w))/2
diag(w) <- 0
cells <- paste0("C",seq_len(n))
dimnames(w) <- list(cells,cells)
obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(1,1,n,sparse=TRUE,
    dimnames=list("gene",cells)))
obj[["RNA_snn"]] <- SeuratObject::as.Graph(as(Matrix::Matrix(w,sparse=TRUE),"generalMatrix"))
fields <- c("partitions","intervals","scores","recommendation","queries","query_idents","raw")
check_run <- function(a,fast,cores,cut,query) {
    ctl <- list(algorithm=a,random.seed=-17L,n.start=4L,n.iter=6L,verbose=FALSE,
                group.singletons=a==1L,resolution=query)
    if (!is.null(fast)) ctl$accelerate <- fast
    MMLResults(suppressMessages(EnumerateLouvain(obj,"RNA_snn",weights="stored",
        louvain_engine="seurat",max_clusters=Inf,r_max=Inf,workers=cores,
        split_points=cut,seurat.control=ctl)))
}
for (a in 1:2) {
    q <- c("0","1/8","1","2","32","1000")
    ref <- check_run(a,FALSE,1L,numeric(),q)
    fast <- check_run(a,NULL,1L,numeric(),q)
    pool <- check_run(a,TRUE,2L,"auto",q)
    stats <- fast$settings$search_plan$reuse
    stopifnot(identical(fast[fields],ref[fields]),identical(pool[fields],ref[fields]),
        !ref$settings$search_plan$accelerated,fast$settings$search_plan$accelerated,
        stats$right_resumes>0,stats$prefix_visits>0,stats$coarse_stops>0,
        length(pool$settings$search_plan$scan_split_points)>3L)
}
