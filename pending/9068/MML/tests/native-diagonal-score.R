library(MML)
core <- getFromNamespace("enumerate_capped_parallel_cpp","MML")
fields <- c("membership","intervals","scores","recommendation")
for (disconnected in c(FALSE,TRUE)) {
  i <- c(1L,1:7); j <- c(1L,2:8); type <- c(1L,rep.int(2L,7)); n <- 8L
  if (disconnected) {
    n <- 14L; i <- c(i,9:12); j <- c(j,10:13); type <- c(type,rep.int(2L,4L))
  }
  run <- function(threads) core(n,i,j,type,c(2^-188,1),numeric(),0L,"1/4","1/2",threads,n)[fields]
  one <- run(1L); two <- run(2L)
  stopifnot(identical(one,two))
  if (!disconnected) stopifnot(one$scores$modularity_exact[1L]==
      "-1/2746232009231672834178157872653354057044780506953015099393")
}
