a<-commandArgs(TRUE); .libPaths(c(a[1],.libPaths()));suppressPackageStartupMessages(library(MML))
cells<-paste0("u",1:6);A<-Matrix::sparseMatrix(i=c(1,2,3,4),j=c(2,1,4,3),x=c(1,1,1,1),dims=c(6,6),dimnames=list(cells,cells))
x<-SeuratObject::CreateSeuratObject(counts=Matrix::sparseMatrix(i=rep(1,6),j=1:6,x=1,dims=c(1,6),dimnames=list("placeholder",cells)))
x[["RNA_snn"]]<-SeuratObject::as.Graph(A)
for(case in c("cap","zero","tie","failed")){
 dr=file.path(a[2],case)
 if(case=="failed"){tryCatch(MMLMonitored(x,dr,graph="missing_snn",workers=2),error=function(e)NULL)
 stopifnot(!file.exists(file.path(dr,"complete")),file.exists(file.path(dr,"interrupted")));next}
 opt=list(object=x,graph="RNA_snn",weights="stored",workers=2L,max_clusters=if(case=="cap")1 else Inf,r_max=if(case=="zero")0 else Inf)
 z<-do.call(MMLMonitored,c(opt,list(progress_dir=dr,save_result=TRUE))); ref<-do.call(EnumerateLouvain,opt)
 stopifnot(file.exists(file.path(dr,"complete")),identical(MMLResults(readRDS(file.path(dr,"result.rds"))),MMLResults(z)))
 fields=c("partitions","scores","intervals","recommendation");stopifnot(identical(MMLResults(ref)[fields],MMLResults(z)[fields]))
}
