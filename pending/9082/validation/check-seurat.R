# Run in validation/serandom with Rscript --vanilla compare.R 9080
# followed by Rscript --vanilla compare.R 9082. No data external to MML.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)>=1L, args[1L] %in% c("9080","9082"))
v <- args[1L]
disk <- v=="9082"
lib <- normalizePath(args[2],winslash="/",mustWork=TRUE)
.libPaths(c(lib,.libPaths()))
suppressPackageStartupMessages(library(MML))
stopifnot(as.character(packageVersion("MML"))==paste0("0.3.1.",v))
if(disk)stopifnot("storage"%in%names(formals(EnumerateLouvain)))
fingerprint <- function() {
    paths <- c(getLoadedDLLs()[["MML"]][["path"]],file.path(find.package("MML"),"R","MML.rdb"))
    vapply(paths,function(path)digest::digest(file=path,algo="sha256",serialize=FALSE),character(1))
}
initial <- fingerprint()
writeLines(c(R.version.string,as.character(packageVersion("SeuratObject")),lib,paste(initial,names(initial))),paste0("identity",v,".txt"))
fields <- c("partitions","scores","intervals","recommendation","raw","queries","query_idents")
pick <- function(x)setNames(lapply(fields,function(n)x[[n]]),fields)
make <- function(w) {
    cells <- paste0("cell",seq_len(nrow(w)))
    dimnames(w)<-list(cells,cells)
    counts <- Matrix::sparseMatrix(i=rep(1L,length(cells)),j=seq_along(cells),
                              x=rep(1,length(cells)),dimnames=list("g",cells))
    obj <- SeuratObject::CreateSeuratObject(counts)
    obj[["RNA_snn"]] <- SeuratObject::as.Graph(as(as(Matrix::Matrix(w,sparse=TRUE),"generalMatrix"),"CsparseMatrix"))
    obj
}
cut <- "4503599627370491/2251799813685248"
cut2 <- "4503599627370491/4503599627370496"
queries <- c("101","0","1","1/2","0.5","3/2",cut,cut2,"1/4","2","4","0")
set.seed(819080L)
graphs <- list(matrix(c(0,1,1,0),2L),matrix(c(1,1,1,1),2L),diag(1,3),
               matrix(c(0,1,0,0,1,0,0,0,0,0,0,1,0,0,1,0),4L))
for(g in 1:16) {
    n <- 3L+(g-1L)%%8L
    w <- matrix(0,n,n)
    w[lower.tri(w)] <- sample(c(0,0,0,1/5,1/2,1),n*(n-1)/2,replace=TRUE)
    w[2,1] <- 1/5
    w <- w+t(w)
    if(g%%3==0)diag(w)<-1
    graphs[[length(graphs)+1L]] <- w
}
if(!disk)saveRDS(graphs,"graphs.rds") else stopifnot(identical(graphs,readRDS("graphs.rds")))
objects <- lapply(graphs,make)
specs <- list()
spec <- function(id,algo,control,hi,cap,split) {
    cl <- list(algorithm=algo,verbose=FALSE,modularity.fxn=1L,group.singletons=TRUE,
               keep.raw=TRUE,random.seed=1L,n.start=1L,n.iter=1L,resolution=queries)
    cl[names(control)] <- control
    specs[[length(specs)+1L]] <<- list(id=id,algorithm=algo,seurat.control=cl,
               r_max=hi,max_clusters=cap,split_points=split)
}
for(a in c(1L,2L,4L)) {
    spec(1L,a,list(),Inf,Inf,c("1","3/2",cut,"2"))
    spec(2L,a,list(group.singletons=FALSE),Inf,1L,c(cut2,"1","2"))
    spec(3L,a,list(),Inf,1L,c("1/4","2"))
    spec(4L,a,list(),0,1L,numeric())
    spec(4L,a,list(group.singletons=FALSE,cluster.name=rep("cell",length(queries))),2,Inf,"auto")
    spec(1L,a,list(resolution=NULL),1,Inf,numeric())
    for(g in 5:20) {
        i<-g-5L
        cl <- list(n.start=if(i%%4<2)1L else 3L,n.iter=if(i%%3==1)1L else 2L,
                  random.seed=as.integer(2020L+g*7L+a),
                  keep.raw=a==4L||bitwAnd(i,1L)==0L,
                  group.singletons=bitwAnd(i,2L)==0L,
                  modularity.fxn=if(bitwAnd(i,4L)==0L)1L else 2L,
                  accelerate=i%%9L!=5L)
        if(i%%7==0)cl["resolution"]<-list(NULL)
        if(a==4L&&i%%4==2){
            cl$initial.membership <- (seq_len(nrow(graphs[[g]]))+1L)%/%2L
            cl$node.sizes <- 1L+seq_len(nrow(graphs[[g]]))%%3L
        }
        spec(g,a,cl,c(Inf,2,1/2,1,5)[1+i%%5],c(1,Inf,3,2,Inf)[1+i%%5],
             list(numeric(),"auto",c("1/4","1/2","1","3/2","2","4"))[[1+i%%3]])
    }
}
if(!disk)saveRDS(specs,"specs.rds") else stopifnot(identical(specs,readRDS("specs.rds")))
if(disk)ref <- readRDS("ref9080.rds")
perform <- function(z,w) {
    cfg <- z[setdiff(names(z),c("id","algorithm"))]
    cfg$workers <- w; cfg$graph <- "RNA_snn"
    cfg$louvain_engine <- "seurat";cfg$k <- 3L;cfg$weights <- "jaccard"
    if(disk){cfg$storage <- "disk"; cfg$output_dir <- tempdir()}
    ans <- suppressMessages(do.call(EnumerateLouvain,c(list(object=objects[[z$id]]),cfg)))
    out <- MMLResults(ans)
    if(disk) {
        stopifnot(inherits(out$partitions,"MMLDiskPartitions"),!is.null(out$raw)==cfg$seurat.control$keep.raw)
        if(!is.null(out$raw)){
            stopifnot(inherits(out$raw$partitions,"MMLDiskPartitions"))
            out$raw$partitions <- MMLReadPartitions(out,raw=TRUE)
        }
        out$partitions <- MMLReadPartitions(out)
    }
    pick(out)
}
differences <- function(x,y)names(x)[!vapply(names(x),function(n)identical(x[[n]],y[[n]]),logical(1))]
trial <- list()
logfile <- paste0("cases",v,".tsv")
issues <- list()
for(i in seq_along(specs)){
    z<-specs[[i]]
    for(w in 1:2){
        id <- paste0("s",i,"w",w)
        x <- tryCatch(perform(z,w),error=function(e) list(error=conditionMessage(e)))
        trial[[id]] <- x
        bad <- character()
        if(!is.null(x$error))bad<-c(bad,x$error)
        if(w==2L&&!identical(x,trial[[paste0("s",i,"w1")]]))
            bad<-c(bad,"workers",differences(x,trial[[paste0("s",i,"w1")]]))
        if(disk&&!identical(x,ref[[id]]))
            bad<-c(bad,"9080",differences(x,ref[[id]]),differences(ref[[id]],x))
        if(length(bad)) {
            issues[[id]]<-list(got=x,expected=if(disk)ref[[id]] else NULL,spec=z,workers=w)
            cat("FAIL",id,paste(unique(bad),collapse=" "),"\n")
        }
        row <- data.frame(id=id,algorithm=z$algorithm,graph=z$id,workers=w,group=z$seurat.control$group.singletons,
           keep=z$seurat.control$keep.raw,fxn=z$seurat.control$modularity.fxn,r_max=z$r_max,cap=z$max_clusters,
           intervals=NROW(x$intervals),raw_intervals=NROW(x$raw$intervals),scores=NROW(x$scores),queries=NROW(x$queries),
           points=sum(x$intervals$lower==x$intervals$upper),filtered=sum(x$queries$status=="filtered_max_clusters"),
           outside=sum(startsWith(as.character(x$queries$status),"outside")),ok=!length(bad),reason=paste(unique(bad),collapse=" "))
        first <- w==1L&&i==1L
        write.table(row,logfile,sep="\t",row.names=FALSE,col.names=first,append=!first,quote=TRUE)
    }
}
if(!disk)saveRDS(trial,"ref9080.rds")
if(length(issues))saveRDS(issues,paste0("issues",v,".rds"))
stopifnot(identical(initial,fingerprint()))
s<-read.delim(logfile)
print(aggregate(cbind(cases=rep(1L,nrow(s)),passed=as.integer(s$ok),intervals,raw_intervals,scores,queries,points,filtered,outside)~algorithm,s,sum))
cat("Version",v,"passed",sum(s$ok),"of",nrow(s),"\n")
stopifnot(!length(issues))
