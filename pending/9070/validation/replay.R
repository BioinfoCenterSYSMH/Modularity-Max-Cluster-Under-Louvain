# Use one fresh R process per stage. All paths are supplied by the caller.
# Rscript replay.R stable|candidate|oracle LIBRARY TRIANGLE_RDS OUTDIR LOWER UPPER
a=commandArgs(TRUE);stopifnot(length(a)==6);mode=a[1];ns=loadNamespace("MML",lib.loc=a[2]);g=readRDS(a[3]);d=a[4];dir.create(d,showWarnings=FALSE,recursive=TRUE);lo=a[5];hi=a[6]
if(is.null(g$type))g$type=g$types
f=file.path(d,"reference.rds");zfile=file.path(d,"trajectory.rds")
if(mode=="stable"){fn=get("enumerate_interval_cpp",ns);fields=c("membership","scores","recommendation","intervals");r=fn(g$n,g$i,g$j,g$type,g$values,g$overlap,g$k,lo,hi,hi!="Inf");saveRDS(r[fields],f);quit()}
if(mode=="candidate"){z=get("MMLContinuousResearch",ns)(g,lo,hi,hi!="Inf",list(chunk=32L,rich_nodes=128L,audit=1L,entries=12000000L,visits=16000000L));stopifnot(z$fallback=="",identical(z$path,readRDS(f)));saveRDS(z$shards[[1]]$trace,zfile);quit()}
stopifnot(mode=="oracle");trace=readRDS(zfile);bounds=list()
for(t in trace){check=function(p,side){q=.Call("mml_reference_trace",g,p,side,PACKAGE="MML");stopifnot(identical(q$action,t$action),identical(q$rounds,t$rounds),identical(q$levels,t$levels));q}
 q=check(t$lo,!t$lc);if(t$lo!=t$hi){q=check(t$lo,TRUE);bounds[[length(bounds)+1L]]=c(t$hi,t$hc,q[['next']],q$closed)};if(t$hc)invisible(check(t$hi,FALSE))}
write.table(do.call(rbind,bounds),file.path(d,"bounds.tsv"),sep="\t",row.names=FALSE,col.names=FALSE,quote=FALSE)
