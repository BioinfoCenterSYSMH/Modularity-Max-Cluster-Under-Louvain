d="MML_9077_checkpoint_20261205";.libPaths(c(file.path(normalizePath(d),"verified/lib"),.libPaths()));library(MML)
root=file.path(d,"test",basename(tempfile("edges-")));dir.create(root); fields=c("membership","scores","recommendation","intervals")
makeg=function(n=3L,i=1:2,j=2:3)list(n=n,i=as.integer(i),j=as.integer(j),type=rep(1L,length(i)),values=1,overlap=1,k=1L)
G=list(makeg(),makeg(4L,c(1,2,3),c(2,3,4)),makeg(3L,integer(),integer()),makeg(2L,1,2))
nn=0L
for (g in G)for(upper in c("0","2","24/11","Inf"))for(cap in c(1L,2L,100L)) {
  a=MML:::enumerate_capped_columns_cpp(g$n,g$i,g$j,g$type,g$values,g$overlap,g$k,"auto",upper,1L,if(cap>=g$n)0L else cap)
  z=MMLCheckpointStart(g,file.path(root,paste0("case",nn)),workers=2L,max_clusters=cap,r_max=upper,parts=5L)
  stopifnot(identical(z[fields],a[fields]));nn=nn+1L
}
g=makeg();p=file.path(root,"bad-input");MMLCheckpointStart(g,p,stop_after=1L,split_points="1")
err=function(x){t=try(x,silent=TRUE);stopifnot(inherits(t,"try-error"));as.character(t)}
e1=err(MMLCheckpointStart(g,p,cells=c("A","B","C"),split_points="1",stop_after=0))
e2=err(MMLCheckpointStart(makeg(3L,1,2),p,split_points="1",stop_after=0))
e3=err(MMLCheckpointStart(g,p,split_points="2",stop_after=0))
file=file.path(p,"tile-000001","data.rds");con=file(file,"ab");writeBin(as.raw(0),con);close(con);e4=err(MMLResume(p))
# The output at an exact point can differ from both sides in real endpoint fixtures.
cases=jsonlite::fromJSON("MML_Ozel_16core_20261203/design/python_qa/flat_r/cases.json",simplifyVector=FALSE)
gf="MML_focus_20261202/ablation/graph-input/triangle.rds";g=readRDS(gf)
rf="G:/SUN_work/MML_server_resources_20261202/Ozel/runs/ozel9062_resume_audit_20261204_184145/windows/linux_high.rds";ref=readRDS(rf)
p=file.path(root,"ozel");s=MMLCheckpointStart(g,p,max_clusters=Inf,r_min="350",r_max="350.02",split_points=c("350.01","350.015"),workers=1,stop_after=1)
z=MMLResume(p,workers=4);stopifnot(identical(do.call(cbind,z$membership),ref$membership),identical(z$intervals,ref$intervals),identical(z$scores,ref$scores),identical(z$recommendation,ref$recommendation))
jsonlite::write_json(list(small=nn,errors=list(e1,e2,e3,e4),Ozel_44256_complete_window=TRUE,partitions=ncol(ref$membership),intervals=nrow(ref$intervals)),file.path(d,"test/edges.json"),auto_unbox=TRUE)


