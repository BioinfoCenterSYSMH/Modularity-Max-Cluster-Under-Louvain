# A local certificate must preserve the four standard result tables at exact points,
# regardless of the caller's environment. All input weights here are exact dyadic integers.
library(MML)
(function() {
keys <- c("MML_CERT_BLOCKS", "MML_CERT_EXTERNAL_BOUND", "MML_CERT_CONFLICT_MERGE")
saved <- Sys.getenv(keys, unset = NA_character_)
on.exit(for (i in seq_along(keys)) {
    if (is.na(saved[[i]])) Sys.unsetenv(keys[[i]]) else do.call(Sys.setenv, setNames(list(saved[[i]]), keys[[i]]))
}, add = TRUE)
scan <- function(w, r, mode) {
    bits <- strsplit(mode, "", fixed=TRUE)[[1L]]
    do.call(Sys.setenv, setNames(as.list(bits), keys))
    ix <- which(upper.tri(w) & w != 0, arr.ind=TRUE)
    a <- w[ix]
    lev <- sort(unique(a))
    MML:::enumerate_interval_cpp(nrow(w), as.integer(ix[,1]), as.integer(ix[,2]),
        as.integer(match(a,lev)), as.double(lev), numeric(), 0L, r, r, TRUE)
}
fields <- c("membership", "intervals", "scores", "recommendation")
compare <- function(w, r) {
    modes <- c("000", "100", "101", "110", "111")
    v <- setNames(lapply(modes, function(s)scan(w,r,s)),modes)
    for (s in modes) stopifnot(identical(v[[s]][fields],v[["000"]][fields]))
    v
}
S <- function(x)x$search_plan$residual_certificate
# Nine-cell crossing. A legal move has a negative local/source score but a better outside score.
w <- matrix(c(0, 13, 12, 14, 0, 11, 4, 0, 16, 13, 0, 2, 14, 0, 6, 0, 0, 0, 12, 2, 0, 0, 0, 0, 0, 11, 7, 14, 14, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 4, 0, 2, 0, 19, 2, 11, 6, 0, 0, 2, 0, 15, 0, 0, 4, 0, 0, 0, 0, 15, 0, 0, 8, 0, 0, 11, 0, 19, 0, 0, 0, 0, 16, 0, 7, 0, 2, 0, 8, 0, 0), 9L, byrow=TRUE)
v <- compare(w,"13/5")
stopifnot(identical(v[["000"]]$membership[,1],c(1L,2L,3L,2L,4L,5L,5L,4L,3L)),
          S(v[["000"]])$attempts==0, S(v[["100"]])$certificate_fallback==1,
          S(v[["110"]])$explicit_boundary_tests>0, S(v[["110"]])$conflicts==0,
          S(v[["101"]])$explicit_boundary_tests==0, S(v[["101"]])$certified_after_merge==1,
          S(v[["111"]])$certified_after_merge==1, S(v[["111"]])$negative_winner_visits>0)
# Two actual exterior comparisons suffice without a merge for this different graph.
g <- matrix(c(0, 7, 2, 0, 1, 0, 12, 7, 0, 0, 4, 0, 0, 0, 2, 0, 0, 0, 0, 7, 3, 0, 4, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 9, 0, 0, 0, 7, 0, 9, 0, 1, 12, 0, 3, 0, 0, 1, 0), 7L, byrow=TRUE)
v <- compare(g,"5/2")
stopifnot(S(v[["100"]])$certificate_fallback==1, S(v[["110"]])$certified==1,
          S(v[["110"]])$explicit_boundary_tests==2, S(v[["110"]])$conflicts==0)
# Interleave 24 or 25 copies on one connected graph with weak edges and a fixed global T.
for (copies in c(24L,25L)) {
    n <- nrow(w)
    G <- matrix(0, n*copies,n*copies)
    for (j in seq_len(copies)) {
        idx <- j+(seq_len(n)-1L)*copies
        G[idx,idx] <- w
    }
    for (j in 2:copies) G[j,j-1] <- G[j-1,j] <- 2^-20
    r <- paste0(13L*copies,"/5")
    b <- scan(G,r,"000")
    z <- scan(G,r,"111")
    stopifnot(identical(b[fields],z[fields]), S(z)$conflicts==copies,
              S(z)$certified_after_merge==as.integer(copies==24L),
              S(z)$certificate_fallback==as.integer(copies==25L))
}
})()
