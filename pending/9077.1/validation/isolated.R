d="MML_9077_checkpoint_20261205";.libPaths(c(file.path(normalizePath(d),"verified/lib"),.libPaths()));library(MML)
z=readRDS("MML_Ozel_two_rounds_20261202/design/round10_audit/peel-small-oracle.rds")
cases=Filter(function(x)x$q$lower!=x$q$upper&&any(x$expected$intervals$lower==x$expected$intervals$upper)&&x$q$include_upper,z)
p=file.path(d,"test",basename(tempfile("isolated-")));dir.create(p);all=list()
for(i in seq_along(cases)){
 v=cases[[i]];q=v$q;exp=v$expected;g=q[c("n","i","j","type","values","overlap","k")];f=exp$intervals;cuts=setdiff(unique(c(f$lower,f$upper)),c("0","Inf",q$lower,q$upper))
 t=file.path(p,as.character(i));a=MMLCheckpointStart(g,t,workers=1,max_clusters=Inf,r_min=q$lower,r_max=q$upper,split_points=cuts,stop_after=1L)
 b=MMLResume(t,workers=3L);b$membership=do.call(cbind,b$membership);stopifnot(identical(b[names(exp)],exp));all[[i]]=names(cases)[i]
};jsonlite::write_json(list(individual_verified=unlist(all),witness="108/95"),file.path(d,"test/isolated.json"),auto_unbox=TRUE)

