# Post-processing research prototype. Only base R is required.
# Membership columns are exact integer vectors; all other fields pass through.
mml_compact <- function(path, checkpoint = 32L) {
  m <- path$membership
  stopifnot(is.matrix(m), is.integer(m), !anyNA(m),
            length(checkpoint)==1L, is.finite(checkpoint),
            checkpoint >= 1L, checkpoint == as.integer(checkpoint))
  n <- nrow(m); p <- ncol(m)
  cols <- vector("list",p)
  key <- logical(p)
  changed <- integer(p)
  prev <- integer()
  for (j in seq_len(p)) {
    l <- unname(m[,j])
    ids <- unique(l)
    # An anchor is the index of the first cell in the same community.
    a <- match(ids, l)[match(l, ids)]
    ix <- if (j==1L) seq_len(n) else which(a != prev)
    changed[j] <- length(ix)
    key[j] <- j==1L || (j-1L) %% checkpoint==0L || 2*length(ix)>=n
    cols[[j]] <- list(a=if(key[j]) a else a[ix], i=if(key[j]) NULL else ix,
                      ids=if(identical(ids,seq_along(ids))) NULL else ids)
    prev <- a
  }
  rest <- path
  rest$membership <- NULL
  structure(list(n=n, p=p, key=key, cols=cols, rest=rest, order=names(path),
                 dimnames=dimnames(m), changed=changed), class="mml_compact_v1")
}
.mml_anchors <- function(c,j,a) {
  z <- c$cols[[j]]
  if (c$key[j]) return(z$a)
  a[z$i] <- z$a; a
}
.mml_labels <- function(z,a) {
  l <- match(a,unique(a))
  if (!is.null(z$ids)) l <- z$ids[l]
  l
}
mml_column <- function(c,j) {
  stopifnot(length(j)==1L,j==as.integer(j),j>=1L,j<=c$p)
  first <- tail(which(c$key[seq_len(j)]),1L)
  a <- NULL
  for(k in seq.int(first,j)) a <- .mml_anchors(c,k,a)
  z <- .mml_labels(c$cols[[j]],a)
  if (!is.null(c$dimnames[[1]])) names(z) <- c$dimnames[[1]]
  z
}
# Calls a user function once per distinct partition, in original result order.
# A consumer can emit a score, write to a sink or maintain an online best score.
mml_visit <- function(c,FUN) {
  a <- NULL
  for(j in seq_len(c$p)) {
    a <- .mml_anchors(c,j,a)
    z <- .mml_labels(c$cols[[j]],a)
    if (!is.null(c$dimnames[[1]])) names(z) <- c$dimnames[[1]]
    FUN(z,j)
  }
  invisible(NULL)
}
mml_expand <- function(c) {
  m <- matrix(0L,c$n,c$p,dimnames=c$dimnames)
  mml_visit(c,function(z,j) m[,j]<<-z)
  x <- c$rest
  x$membership <- m
  x[c$order]
}
