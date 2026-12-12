args<-commandArgs(TRUE)
lib<-normalizePath(args[1]); tag<-args[2]; id<-args[3]; upper<-args[4]; procs<-as.integer(args[5])
.libPaths(c(lib,.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(Seurat);library(MML)})
v=as.character(packageVersion("MML"))
stopifnot(v %in% c("0.3.1.9079","0.3.1.9080"),identical(normalizePath(find.package("MML")),normalizePath(file.path(lib,"MML"))))
if(id=="sh"){
  g=readRDS(Sys.getenv("SHEKHAR_GRAPH"))[["RNA_snn"]]
}else if(id=="nf"){
  g=readRDS(Sys.getenv("NORMALFIBRO_GRAPH"))
}else { g=readRDS(Sys.getenv("BLOOD_GRAPH"))$g }
n=nrow(g)
cells=rownames(g)
obj=CreateSeuratObject(Matrix(1,1,n,sparse=TRUE,dimnames=list("gene",cells)))
obj[["RNA_snn"]]=g
ctrl=list(algorithm=1L,n.start=10L,n.iter=10L,random.seed=0L,modularity.fxn=1L,
 group.singletons=TRUE,resolution=c("0","4/5",upper,"99999"),verbose=FALSE)
if (v=="0.3.1.9080" && length(args)>5)ctrl$accelerate=as.logical(args[6])
complete <- id=="bl" && upper=="Inf"
cap <- if (complete) 101L else Inf
if (complete) ctrl$resolution <- 0.8
edge=Matrix::summary(Matrix::drop0(Matrix::triu(g,k=1L)))
s=round(40*edge$x/(1+edge$x))
stopifnot(all(s/(40-s)==edge$x))
sha=digest::digest(list(edge$i,edge$j,s),algo="sha256")
if(id=="sh")stopifnot(sha=="7baed6b66d26dcebb7d49fd2bae652e912a6ae016c0175ec97f28fd4a5e37b9c")
if(id=="nf")stopifnot(sha=="f60505c751087c19219a6df385bcf9b7d0a078a1d8f7dc0bb9d18adb94ff5ec9")
invisible(gc())
cat("BEGIN ",tag,format(Sys.time()),"\n");flush.console()
t=system.time({
 z=MMLResults(suppressMessages(EnumerateLouvain(obj,"RNA_snn",k=20L,weights="jaccard",
 r_max=upper,max_clusters=cap,workers=procs,split_points=if(procs>1L)"auto" else numeric(),
 louvain_engine="seurat",seurat.control=ctrl)))
})
fields=c("partitions","intervals","scores","recommendation","queries","query_idents","raw")
x=z[fields]
out=list(dataset=id,n=n,edges=nrow(edge),graph_digest=sha,version=v,r_max=upper,threads=procs,elapsed=t[["elapsed"]],
 cpu=sum(t[c(1,2)]),partitions=nrow(z$scores),intervals=nrow(z$intervals),
 sha256=digest::digest(x,algo="sha256"),plan=z$settings$search_plan)
if (complete && nzchar(Sys.getenv("FROZEN_REFERENCE"))) {
  out$historical_identity <- identical(x,readRDS(Sys.getenv("FROZEN_REFERENCE"))[fields])
  stopifnot(out$historical_identity)
}
ref=file.path("validation",paste0(id,"-",gsub("/","_",upper),"-reference.rds"))
if(v=="0.3.1.9079" && !file.exists(ref)) saveRDS(x,ref)
if(file.exists(ref)){ old=readRDS(ref); out$identical=identical(x,old); if(!out$identical) print(fields[!vapply(fields,function(f)identical(old[[f]],x[[f]]),logical(1))]) }
jsonlite::write_json(out,paste0("validation/",tag,".json"),auto_unbox=TRUE,digits=NA,pretty=TRUE)
print(unlist(out[c("elapsed","partitions","intervals","identical")]))
if(file.exists(ref))stopifnot(out$identical)
