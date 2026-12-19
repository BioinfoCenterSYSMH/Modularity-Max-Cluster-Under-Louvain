args <- commandArgs(TRUE)
.libPaths(c(args[1],.libPaths()))
suppressPackageStartupMessages(library(MML))
z <- readRDS(file.path(args[2],"fit.rds"))
m <- 6000
Tsum <- m*(m+1)
k <- as.numeric(m:0)
ids <- paste0("P",seq_along(k))
# A pair of weight w joins iff Tsum*w - r*w^2 is strictly positive.
# Different pairs never have a common candidate, so the joined weights are 1..k.
fraction <- function(p,q) {
    u <- abs(p)
    v <- q
    while (v > 0) {
        a <- u %% v
        u <- v
        v <- a
    }
    if (q==u) sprintf("%.0f",p/u) else sprintf("%.0f/%.0f",p/u,q/u)
}
cuts <- vapply(m:1,function(w)fraction(Tsum,as.numeric(w)),"")
stopifnot(identical(z$intervals$partition,ids),identical(z$scores$partition,ids),
          identical(z$intervals$lower,c("0",cuts)),identical(z$intervals$upper,c(cuts,"Inf")),
          all(z$intervals$lower_closed),!any(z$intervals$upper_closed),
          all(z$intervals$n_clusters==2*m-k),all(z$scores$n_clusters==2*m-k))
# Each joined pair contributes (2w/T) - (2w/T)^2 and each split pair
# contributes -2(w/T)^2. Integer intermediates are exact below 2^53.
s2 <- function(n) n*(n+1)*(2*n+1)/6
numer <- Tsum*k*(k+1)-2*(s2(m)+s2(k))
stopifnot(Tsum^2<2^53,all(diff(numer)<0))
expected <- vapply(numer,function(x)fraction(x,Tsum^2),"")
stopifnot(identical(z$scores$modularity_exact,expected),identical(z$scores$is_max,k==m),
          z$recommendation$partition=="P1",z$recommendation$status=="minimum_attained",
          z$recommendation$recommended_resolution=="0")
for (which in split(seq_along(k),ceiling(seq_along(k)/32))) {
    a <- MMLReadPartitions(z,partitions=which)
    stopifnot(identical(names(a)[-1],ids[which]),
              identical(a[[1]],sprintf("c%05d",seq_len(m*2))))
    for (i in seq_along(which)) {
        p <- k[which[i]]
        labels <- as.integer(c(rep(seq_len(p),each=2L),p+seq_len(2*(m-p))))
        stopifnot(identical(a[[1L+i]],labels))
    }
}
jsonlite::write_json(list(independent_closed_form=TRUE,events=m,joined_pair_test="r < 36006000/w",
    exact_Q_count=length(k),assignments=length(k)*2*m,lower_closed_upper_open=TRUE,
    best=ids[1],maximum_Q=expected[1],minimum_resolution="0"),"theory.json",pretty=TRUE,auto_unbox=TRUE)
