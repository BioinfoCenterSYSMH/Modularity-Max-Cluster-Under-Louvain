a=commandArgs(TRUE);ns=loadNamespace("MML",lib.loc=a[1]);g=readRDS(a[4]);ref=readRDS(a[5]);f=get("enumerate_interval_cpp",ns)
t=system.time(z<-f(g$n,g$i,g$j,g$type,g$values,g$overlap,g$k,"0","20",TRUE)); e=z$events
# Compare compacted ordered runs, while retaining a distinct answer at any singleton.
compact=function(e){
 out=list()
 for(i in seq_along(e$lo)){k=length(out);s=list(lo=e$lo[[i]],hi=e$hi[[i]],lc=as.integer(e$lc[[i]]),rc=as.integer(e$rc[[i]]),lab=e$labels[[i]])
 if(k){stopifnot(out[[k]]$hi==s$lo,out[[k]]$rc!=s$lc)
 if(identical(out[[k]]$lab,s$lab)){out[[k]]$hi=s$hi;out[[k]]$rc=s$rc;next}}
 out[[k+1]]=s};out}
stopifnot(all(lengths(e$labels)==42810),length(ref$lo)==193)
e$hi[length(e$hi)]=a[3];e$rc[length(e$rc)]=1L
stopifnot(identical(compact(e),compact(ref)))
jsonlite::write_json(c(z[setdiff(names(z),"events")],list(wall=unname(t[3]),cert=as.list(get("terminal_cut_stats_cpp",ns)()),intervals=length(compact(e)))),a[2],auto_unbox=TRUE,digits=12)
