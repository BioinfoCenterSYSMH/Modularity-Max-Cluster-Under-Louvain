library(MML)
# An exact tie yields a partition that is present only at 24/11.
w <- matrix(c(0,0,2,0,1,0,0,1,
 0,0,0,3,4,3,0,3,
 2,0,0,0,4,1,2,3,
 0,3,0,0,0,0,0,0,
 1,4,4,0,0,0,2,0,
 0,3,1,0,0,0,1,0,
 0,0,2,0,2,1,0,0,
 1,3,3,0,0,0,0,0),8,byrow=TRUE)
edges <- which(upper.tri(w)&w>0,arr.ind=TRUE); v <- sort(unique(w[edges]))
g <- list(n=8L,i=edges[,1],j=edges[,2],type=match(w[edges],v),values=v,overlap=numeric(),k=0L)
run <- function(...) MMLContinuousResearch(g,control=list(...))
ref <- run(enabled=0)$path
stopifnot(any(ref$intervals$lower=="24/11"&ref$intervals$upper=="24/11"))
for (z in list(run(),run(chunk=2L,rich_nodes=2L,cuts=c("1","24/11"),workers=2L),
               run(checkpoint=0L),run(rows=0L,blocks=0L,coarse=0L),run(band=0L,rich_nodes=0L)))
 stopifnot(z$fallback=="",identical(z$path,ref))
z <- run(visits=1L)
stopifnot(z$fallback=="work_or_storage_budget",identical(z$path,ref))
