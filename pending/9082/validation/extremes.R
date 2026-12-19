# Additional range tests on the installed preview

suppressPackageStartupMessages({library(MML);library(Matrix);library(SeuratObject)})
root<-tempdir()
x<-VerifyLouvainExample("ten_cells")
v<-c("0","1e-5000","1e5000","45/17",paste0("1",strrep("0",130),"/",strrep("9",130)),"Inf")
cfg<-list(c(1L,1L),c(2L,1L),c(4L,1L),c(1L,2L))
trial<-function(engine,ctrl,hi){
   run<-function(w,mode) suppressMessages(MMLResults(EnumerateLouvain(x,r_max=hi,workers=w,
      louvain_engine=engine,seurat.control=ctrl,storage=mode,output_dir=root,
      split_points="auto",max_clusters=Inf)))
   a<-run(1L,"memory"); b<- run(2L,"disk")
   keys<-c("scores","recommendation","intervals","queries","query_idents")
   stopifnot(identical(MMLReadPartitions(b),a$partitions),
             all(vapply(keys,function(k)identical(a[[k]],b[[k]]),logical(1))))
   if(!is.null(a$raw)) stopifnot(identical(MMLReadPartitions(b,raw=TRUE),a$raw$partitions),identical(a$raw$intervals,b$raw$intervals))
   data.frame(engine=engine,alg=if(is.null(ctrl))0 else ctrl$algorithm,fxn=if(is.null(ctrl))0 else ctrl$modularity.fxn,
              limit=hi,partitions=nrow(a$scores),intervals=nrow(a$intervals),pass=TRUE)
}
ans<-list()
for(hi in v){
   ans[[length(ans)+1L]]<-trial("simple",NULL,hi)
   for(pair in cfg)ans[[length(ans)+1L]]<-trial("seurat",list(algorithm=pair[1],modularity.fxn=pair[2],
       n.start=1L,n.iter=1L,resolution=c("0","45/17","1"),verbose=FALSE),hi)
}
z<-do.call(rbind,ans)
write.table(z,"extremes.tsv",sep="\t",row.names=FALSE,quote=FALSE)
cat("PASS",nrow(z),"cases\n")
