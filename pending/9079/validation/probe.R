source("validation/graph.R")
Sys.setenv(PKG_CPPFLAGS=paste0('-I"', normalizePath(Sys.getenv("MML9078_SRC","../9078/MML/src"),winslash="/"),'"'))
Rcpp::sourceCpp("validation/probe.cpp",cacheDir="validation/probe-build")
degree <- as.numeric(Matrix::rowSums(g)-Matrix::diag(g))
critical <- sum(degree)*edges$x/(degree[edges$i]*degree[edges$j])
pts <- c(0,1,2,4,6,8,10,seq(12,50,2),60,80,100,150,200,500)
z<-fixed_points(n,edges$i,edges$j,match(edges$x,wt),wt,ov,as.character(pts))
out<-do.call(rbind,lapply(seq_along(pts),function(i){
  sizes<-table(z[,i])
  active<-critical>pts[i]
  index<-unique(c(edges$i[active],edges$j[active]))
  data.frame(r=pts[i],raw=length(sizes),single=sum(sizes==1L),final=if(all(sizes==1L)) n else sum(sizes>1L),
             active=length(index),positive=sum(active))
}))
print(out)
print(range(critical))
write.table(out,"validation/probe.tsv",sep="\t",row.names=FALSE,quote=FALSE)
