args=commandArgs(TRUE); d=normalizePath("MML_9077_checkpoint_20261205",winslash="/"); .libPaths(c(file.path(d,"verified/lib"),.libPaths())); library(MML);library(SeuratObject)
mode=args[1];run=args[2];p=file.path(d,"test",run)
g=readRDS("G:/SUN_work/MML_NormalFibro_timing_inputs_20261129/graphs/n001000_rep01.rds"); cells=colnames(g);e=summary(Matrix::triu(g,k=1));w=unique(e$x);graph=list(n=1000L,i=e$i,j=e$j,type=match(e$x,w),values=w,overlap=round(40*w/(1+w)),k=20L)
start=function(n,stop=Inf) MMLCheckpointStart(graph,p,workers=n,max_clusters=Inf,split_points=c("1/40","1/20","1/10","1/3","1","2","5","25","100"),cells=cells,stop_after=stop)
if(mode=="start"){start(1);quit("no")}
if(mode=="pause"){stopifnot(MMLPause(p));quit("no")}
if(mode=="lock"){stopifnot(inherits(try(MMLResume(p),silent=TRUE),"try-error"));quit("no")}
if(mode=="resume"){
 ret=MMLResume(p,workers=10);stopifnot(identical(ret$cell_axis,cells))
 count=Matrix::sparseMatrix(i=rep.int(1L,1000),j=1:1000,x=1,dims=c(1,1000),dimnames=list("feature",cells));obj=CreateSeuratObject(counts=count);obj[["RNA_snn"]]=g
 out=EnumerateLouvain(obj,graph="RNA_snn",k=20L,weights="jaccard",max_clusters=Inf,workers=10L,split_points=c("1/40","1/20","1/10","1/3","1","2","5","25","100"),checkpoint_dir=p)
 z=out@tools[["SUNLouvainPath"]];ref=readRDS("MML_engineering_20261202/validation1000/beta13/reference.rds");stopifnot(identical(z[names(ref)],ref))
 sz=MMLCheckpointStatus(p);ss=lapply(list.dirs(p,recursive=FALSE)[grepl("/tile-",list.dirs(p,recursive=FALSE))],function(x)readRDS(file.path(x,"data.rds"))$block$scheduler)
 stopifnot(max(vapply(ss,function(x)sum(x$root_jobs+x$branch_jobs>0),0L))>=2)
 jsonlite::write_json(list(cells=1000,tiles=sz$committed,partitions=nrow(z$scores),intervals=nrow(z$intervals),output_sha256=digest::digest(serialize(z[names(ref)],NULL,version=2),serialize=FALSE,algo="sha256"),active_native_threads=lapply(ss,function(s) sum(s$root_jobs+s$branch_jobs>0))),paste0(p,"-verified.json"),auto_unbox=TRUE)
}




