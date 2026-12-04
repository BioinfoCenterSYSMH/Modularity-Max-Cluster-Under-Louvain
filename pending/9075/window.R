a<-commandArgs(TRUE); ns<-loadNamespace("MML",lib.loc=a[1]);g<-readRDS(a[3]); cells<-NULL
method<-get("enumerate_interval_cpp",ns); f<-c("membership","intervals","scores","recommendation")
gc(); tt<-system.time(x<-method(g$n,g$i,g$j,g$type,g$values,g$overlap,g$k,a[4],a[5],TRUE))
h<-digest::digest(serialize(x[f],NULL,version=2),serialize=FALSE,algo="sha256")
v<-if(exists("terminal_cut_stats_cpp",ns,inherits=FALSE))as.list(get("terminal_cut_stats_cpp",ns)()) else NULL
jsonlite::write_json(list(wall=unname(tt[3]),cpu=unname(sum(tt[1:2])),hash=h,P=ncol(x$membership),segments=nrow(x$intervals),certificate=v),a[2],auto_unbox=TRUE,digits=12)
