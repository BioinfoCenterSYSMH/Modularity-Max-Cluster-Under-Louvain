library(MML)
local({
  p <- tempfile("mml-checkpoint-test-")
  g <- list(n=4L,i=c(1L,2L,3L,1L),j=c(2L,3L,4L,4L),type=rep(1L,4),values=1,overlap=1,k=1L)
  x <- MMLCheckpointStart(g,p,split_points=c("1/2","1"),max_clusters=Inf,workers=1L,stop_after=1L)
  stopifnot(inherits(x,"MMLCheckpointStatus"),x$committed==1L)
  z <- MMLResume(p,workers=2L)
  y <- MML:::enumerate_capped_columns_cpp(g$n,g$i,g$j,g$type,g$values,g$overlap,g$k,"auto","Inf",1L,0L)
  fields <- c("membership","intervals","scores","recommendation")
  stopifnot(identical(z[fields],y[fields]))
})

# Frozen Linux triangles use the plural field name. R's partial $ matching
# would otherwise find types when testing whether the exact type key exists.
local({
  g <- list(n=2L,i=1L,j=2L,types=1L,values=1,overlap=1,k=1L)
  d <- tempfile("mml-plural-")
  x <- MMLCheckpointStart(g,d,workers=1L,max_clusters=Inf)
  names(g)[names(g)=="types"] <- "type"
  y <- MMLCheckpointStart(g,d,workers=2L,max_clusters=Inf)
  cols <- c("membership","scores","intervals","recommendation")
  stopifnot(identical(x[cols],y[cols]))
})
