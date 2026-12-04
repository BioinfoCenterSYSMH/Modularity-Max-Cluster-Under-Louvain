a<-commandArgs(TRUE);lib<-a[1];out<-a[2];dir.create(out,showWarnings=FALSE,recursive=TRUE)
.libPaths(c(lib,.libPaths()));library(MML);library(SeuratObject)
for(dataset in c("hesc","fibro","ten_cells")){
 if(dataset=="fibro"){graph<-readRDS(a[3]); cells<-colnames(graph);k<-20L}
 else {i<-readRDS(system.file("extdata",paste0(dataset,"_graph.rds"),package="MML"));cells<-i$cells;k<-i$k
 v<-i$overlap/(2*k-i$overlap);n<-length(cells)
 graph<-as.Graph(Matrix::sparseMatrix(i=c(i$i,i$j,seq_len(n)),j=c(i$j,i$i,seq_len(n)),x=c(v,v,i$diagonal),dims=c(n,n),dimnames=list(cells,cells)))}
 n<-length(cells);obj<-CreateSeuratObject(counts=Matrix::sparseMatrix(i=rep(1L,n),j=seq_len(n),x=1,dims=c(1,n),dimnames=list("placeholder",cells)))
 obj[["RNA_snn"]]<-graph
 for(w in c(1L,4L)){
  expected<-NULL
  for(j in 1:4){
   journal<-j %in% 2:3;id<-paste(dataset,w,j,sep="-"); dir<-file.path(out,id)
   f<-if(journal) MMLMonitored else EnumerateLouvain
   args<-list(object=obj,graph="RNA_snn",k=k,weights="jaccard",max_clusters=Inf,workers=w)
   if(journal)args$progress_dir<-dir
   gc(); tm<-system.time(z<-do.call(f,args));v<-MMLResults(z)[c("partitions","intervals","scores","recommendation")]
   h<-digest::digest(v,algo="sha256",serializeVersion=2L); if(is.null(expected))expected<-h;stopifnot(identical(expected,h))
   jsonlite::write_json(list(dataset=dataset,n=n,workers=w,arm=if(journal)"on" else "off",seconds=unname(tm[3]),cpu=unname(sum(tm[1:2])),hash=h,partitions=nrow(v$scores),intervals=nrow(v$intervals)),paste0(dir,".json"),auto_unbox=TRUE)
  }
 }
}
