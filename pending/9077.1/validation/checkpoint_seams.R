d=normalizePath("MML_9077_checkpoint_20261205",winslash="/");.libPaths(c(file.path(d,"verified/lib"),.libPaths()));library(MML);f=c("membership","intervals","scores","recommendation")
spec=jsonlite::fromJSON("MML_Ozel_16core_20261203/design/python_qa/flat_r/cases.json",simplifyVector=FALSE)
int=function(x)as.integer(unlist(x,use.names=FALSE));num=function(x)as.double(unlist(x,use.names=FALSE));p=file.path(d,"test",basename(tempfile("seams-")));dir.create(p);nsing=nt=nc=0
for(a in spec) {
 g=list(n=int(a$n),i=int(a$ordered$i),j=int(a$ordered$j),type=int(a$ordered$types),values=num(a$values),overlap=num(a$overlap),k=int(a$k))
 b=MML:::enumerate_capped_columns_cpp(g$n,g$i,g$j,g$type,g$values,g$overlap,g$k,"auto","Inf",1L,0L); cuts=setdiff(unique(c(b$intervals$lower,b$intervals$upper)) ,c("0","Inf"))
 q=file.path(p,as.character(a$key));x=MMLCheckpointStart(g,q,workers=1,max_clusters=Inf,split_points=cuts,stop_after=1L);z=MMLResume(q,workers=4);stopifnot(identical(z[f],b[f]))
 nc=nc+1;nt=nt+length(cuts);nsing=nsing+sum(b$intervals$lower==b$intervals$upper)
};jsonlite::write_json(list(graphs=nc,exact_interior_cuts=nt,isolated_points=nsing),file.path(d,"test/checkpoint_seams.json"),auto_unbox=TRUE)

