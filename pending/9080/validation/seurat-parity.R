# Cross-version equivalence of exact Seurat Louvain results on synthetic graphs.
# Usage, from an empty scratch directory and two fresh R sessions
#   MML_TEST_LIB=/path/to/9079/library Rscript seurat-parity.R baseline
#   MML_TEST_LIB=/path/to/9080/library Rscript seurat-parity.R candidate
# MML_TEST_OUTPUT can name a separate scratch directory for evidence.
# MML_TEST_VERSION optionally selects a different candidate package version.
# MML_TEST_SUITE=cache runs only the 31- to 80-node cache and tie stress suite.
# Use one thread for BLAS and OpenMP. The MML comparisons use 1 and 2 workers.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, args %in% c("baseline","candidate"))
baseline <- args == "baseline"
out <- Sys.getenv("MML_TEST_OUTPUT", ".")
if (!dir.exists(out)) dir.create(out, recursive = TRUE)
suite <- Sys.getenv("MML_TEST_SUITE","small")
stopifnot(suite %in% c("small","cache"))
tag <- if (suite=="small") "parity" else "cache"
oldfile <- file.path(out,if(suite=="small") "seurat-reference-9079.rds" else "seurat-cache-9079.rds")
target <- if (baseline) "0.3.1.9079" else Sys.getenv("MML_TEST_VERSION", "0.3.1.9080")
where <- normalizePath(Sys.getenv("MML_TEST_LIB"), winslash = "/", mustWork = TRUE)
.libPaths(c(where,.libPaths()))
suppressPackageStartupMessages({library(MML); library(SeuratObject); library(Matrix)})
stopifnot(identical(as.character(packageVersion("MML")),target),
          identical(normalizePath(find.package("MML")),normalizePath(file.path(where,"MML"))))
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(9080L)
final <- c("partitions","intervals","scores","recommendation","queries","query_idents")
fields <- c(final, "raw")

# The entries are in R's upper-triangle order, with one entry per unordered pair.
triangle <- function(n,x) {
  stopifnot(length(x) == n*(n-1L)/2L)
  m <- matrix(0,n,n)
  m[upper.tri(m)] <- x
  m + t(m)
}
sparse_edges <- function(n,a,b,w) {
  m <- matrix(0,n,n)
  m[cbind(a,b)] <- w
  m + t(m)
}
graphs <- list()
add <- function(id,w,starts=5L,iters=4L,seed=13L,cap=Inf,limit="Inf",mode="stored",k=NULL) {
  graphs[[id]] <<- list(id=id, w=w, starts=starts, iters=iters, seed=seed,
                        cap=cap, limit=limit, mode=mode, k=k)
}
# Each of these four matrices has a genuine isolated interior point under its
# matching algorithm and objective. The same graph is also tested with the other three.
add("point21",triangle(6,c(0,0,0,0,3,0,2,1,0,1,3,0,3,0,0))/4)
add("point22",triangle(7,c(2,1,1,1,1,2,2,2,2,2,1,1,1,2,0,0,1,0,0,3,0))/4)
add("point11",triangle(8,c(2,1,2,0,0,1,0,3,1,0,0,1,1,2,1,1,1,0,1,2,1,2,1,0,1,3,2,1))/4)
add("point12",triangle(7,c(3,3,1,3,1,0,1,1,1,0,2,1,3,0,3,1,3,3,1,0,3))/4)
special <- c(point11="31/20",point12="1/2",point21="26/25",point22="1/4")
# Four starts have constant trajectories near 13/14, where their scores cross.
add("start_cross",sparse_edges(7,c(1,1,1,1,2,3,3,3,3,4,4),c(2,4,6,7,5,4,5,6,7,6,7),
    c(4,1,4,1,4,2,4,2,2,1,1)),4L,2L,0L,limit="1")
add("finite_tie",triangle(2,49/64),1L,1L,0L,limit="2")
add("cap_gaps",sparse_edges(8,c(1,3,5,7),c(2,4,6,8),c(1,2,4,8)),3L,9L,-52L,2L)
add("all_single",diag(1,7),2L,1L,-2147483647L,1L)
add("zero_only",triangle(3,c(3,4,5)),4L,3L,4L,limit="0")
add("repeated",matrix(1,8,8),10L,10L,0L,3L)
add("isolates",sparse_edges(9,c(1,2,4,5),c(2,3,5,6),c(1,1,1,1)),6L,9L,2147483647L,2L)
add("subnormal_mix",triangle(4,c(2^-1074,1,2^-150,0,1,0.5)),2L,3L,-17L,2L)
add("wide",triangle(5,c(2^200,1,2^-150,0,1,0.5,2^-17,2^73,0,15)),4L,2L,-17L)
add("compact_max",triangle(3,c(2^62-1024,1022,1)),5L,7L,3L)
add("wide_min",triangle(3,c(2^62-1024,1023,1)),5L,7L,3L)
add("tiny_gap",triangle(4,c(1+2^-52,1,1-2^-53,0,0,1)),4L,3L,1L)
add("ring",sparse_edges(14,1:14,c(2:14,1),rep(c(1,4),7)),10L,10L,0L)
for (j in seq_len(19L)) {
  n <- 4L + j%%10L
  count <- n*(n-1L)/2L
  mode <- c("stored","jaccard","stored","auto")[(j-1L)%%4L+1L]
  k <- if (mode=="stored") NULL else 3L
  values <- if (mode=="jaccard") c(0,0,0,1/5,1/2,1) else if (mode=="auto")
    c(0,0,0.1,0.32,0.77,1) else if (j%%4L==3L)
    c(0,0,0,0.1,1,2^-91,0.75) else c(0,0,0,1,1,2,5,17)
  w <- triangle(n,sample(values,count,replace=TRUE))
  if (j%%5L==0L) w[n,] <- w[,n] <- 0
  if (j%%2L==0L) diag(w) <- 1
  add(sprintf("random%02d",j),w,c(1L,2L,5L,10L)[j%%4L+1L],
      c(1L,2L,8L,10L)[j%%4L+1L], (j-10L)*73L,
      c(Inf,1,2,4,Inf)[j%%5L+1L],c("Inf","Inf","Inf","1/3","13/14","3")[j%%6L+1L],mode,k)
}
if (suite=="cache") {
  # Keep the active subgraphs fixed and vary the total number of cells.
  # The original and contracted graphs exercise both sides of the cache gate.
  motif <- graphs$point11$w
  graphs <- list()
  for (n in c(31L,32L,33L,65L,80L)) {
    w <- matrix(0,n,n)
    for (j in seq_len(n%/%8L)) {
      ix <- 8L*(j-1L)+seq_len(8L)
      w[ix,ix] <- motif
    }
    add(paste0("ties",n),w,3L,4L,17L,cap=ceiling(n/3))
  }
  n <- 48L
  w <- matrix(0,n,n)
  w[upper.tri(w)] <- sample(c(0,0,0,1,2,2,4,8),n*(n-1L)/2L,TRUE)
  w <- w + t(w)
  add("dense48",w,3L,5L,-127L,cap=12L)
  w[1,2] <- w[2,1] <- 2^-90
  add("dense48wide",w,2L,3L,2147483647L,cap=4L,limit="1")
  m <- 40L
  w <- sparse_edges(2*m,seq.int(1L,2*m,2L),seq.int(2L,2*m,2L),rep(1:5,8L)/8)
  w <- w + sparse_edges(2*m,seq.int(2L,2*m,2L),c(seq.int(3L,2*m,2L),1L),rep(c(1,3),20L)/64)
  add("pair_ring",w,6L,6L,-79L,cap=24L)
}

make_object <- function(w) {
  n <- nrow(w)
  ids <- paste0("v",seq_len(n))
  dimnames(w) <- list(ids,ids)
  counts <- Matrix(1,1,n,sparse=TRUE,dimnames=list("gene",ids))
  z <- CreateSeuratObject(counts)
  z[["RNA_snn"]] <- as.Graph(as(Matrix(w,sparse=TRUE),"generalMatrix"))
  z
}
check_same <- function(x,y,what,key) {
  if (identical(x,y)) return(invisible(TRUE))
  bad <- union(names(x),names(y))
  bad <- bad[!vapply(bad,function(k)identical(x[[k]],y[[k]]),logical(1))]
  saveRDS(list(expected=x,observed=y,key=key,mode=what),file.path(out,"seurat-parity-mismatch.rds"))
  stop(key," ",what," disagrees in ",paste(bad,collapse=", "))
}
shorten <- function(x) {
  x$queries$raw_partition[] <- NA_character_
  x[final]
}
check_endpoints <- function(x,upper,algorithm,objective,case) {
  r <- x$raw$intervals
  effective <- if (objective==2 && upper %in% c("2","3","Inf")) "1" else upper
  n <- nrow(r)
  stopifnot(n>=1L, r$lower[1]=="0", r$lower_closed[1],
            r$upper[n]==effective, r$upper_closed[n]==(effective!="Inf"))
  if (n > 1L) stopifnot(identical(r$lower[-1],r$upper[-n]),
                       all(xor(r$lower_closed[-1],r$upper_closed[-n])))
  pts <- unique(c(r$lower,r$upper[r$upper!="Inf"]))
  ids <- match(pts,x$queries$resolution)
  stopifnot(!anyNA(ids))
  for (i in seq_along(pts)) {
    at <- pts[i]
    owner <- which((r$lower==at & r$lower_closed)|(r$upper==at & r$upper_closed))
    stopifnot(length(owner)==1L,x$queries$raw_partition[ids[i]]==r$partition[owner])
  }
  inner <- r$lower==r$upper & r$lower!="0" & r$lower!=effective
  if (case==paste0("point",algorithm,objective)) {
    stopifnot(any(inner & r$lower==special[[case]]))
  }
  if (case=="start_cross" && algorithm==1L && objective==1L) {
    left <- r$partition[r$upper=="13/14" & !r$upper_closed]
    right <- r$partition[r$lower=="13/14" & r$lower_closed]
    stopifnot(length(left)==1L,length(right)==1L,
      identical(as.integer(x$raw$partitions[[left]]),c(2L,2L,1L,1L,1L,2L,1L)),
      identical(as.integer(x$raw$partitions[[right]]),c(3L,2L,1L,1L,2L,3L,1L)))
  }
  # Query labels and the corresponding canonical final column agree up to names.
  for (q in seq_len(nrow(x$queries))) {
    z <- x$query_idents[[q+1L]]
    if (x$queries$status[q]=="ok") {
      y <- x$partitions[[x$queries$partition[q]]]
      stopifnot(identical(match(z,unique(z)),match(y,unique(y))))
    } else stopifnot(all(is.na(z)))
  }
  c(raw_rows=n,final_rows=nrow(x$intervals),points=length(pts),isolated=sum(inner),
    excluded=sum(x$queries$status=="filtered_max_clusters"))
}
reference <- if (baseline) list() else readRDS(oldfile)
report <- list()
for (d in graphs) {
  obj <- make_object(d$w)
  for (alg in 1:2) for (fx in 1:2) for (merge in c(TRUE,FALSE)) {
    key <- paste(d$id,alg,fx,as.integer(merge),sep="_")
    run <- function(workers=1L,keep=TRUE,q=NULL,splits=character(),legacy=FALSE) {
      ctl <- list(algorithm=alg,modularity.fxn=fx,n.start=d$starts,n.iter=d$iters,
        random.seed=d$seed,group.singletons=merge,keep.raw=keep,resolution=q,verbose=FALSE)
      if (legacy) ctl$accelerate <- FALSE
      old_rng <- .Random.seed
      r <- MMLResults(suppressMessages(EnumerateLouvain(obj,graph="RNA_snn",weights=d$mode,k=d$k,
        workers=workers,split_points=splits,r_max=d$limit,max_clusters=d$cap,
        louvain_engine="seurat",seurat.control=ctl)))
      stopifnot(identical(.Random.seed,old_rng))
      r
    }
    if (baseline) {
      a <- run()
      endpoints <- a$raw$intervals
      q <- unique(c("0","4/5","1/9","13/14","1","2","4","17","1e10","1e-120",
                     "1/2","2/4","0.5",endpoints$lower,endpoints$upper))
      q <- q[q!="Inf"]
      b <- run(1L,TRUE,q)
      check_same(a[c(fields[1:4],"raw")],b[c(fields[1:4],"raw")],"adding endpoint queries",key)
      reference[[key]] <- list(query=q,full=b[fields],compact=b$settings$search_plan$compact_weights)
    } else {
      q <- reference[[key]]$query
      b <- run(1L,TRUE,q)
      check_same(reference[[key]]$full,b[fields],"unsplit complete",key)
    }
    test <- check_endpoints(b,d$limit,alg,fx,d$id)
    compact <- reference[[key]]$compact
    if (d$id=="compact_max") stopifnot(compact)
    if (d$id=="wide_min") stopifnot(!compact)
    reduced <- shorten(b)
    if (!baseline) {
      # Use the old raw endpoints as thread boundaries, including isolated points.
      splits <- unique(c("1/7","1/3","13/14","1","2","29",b$raw$intervals$lower))
      split <- run(2L,TRUE,q,splits)
      check_same(reference[[key]]$full,split[fields],"parallel complete",key)
      if(target!="0.3.1.9079") {
        legacy <- run(1L,TRUE,q,legacy=TRUE)
        check_same(reference[[key]]$full,legacy[fields],"explicit opt-out",key)
      }
      if (d$limit!="0") stopifnot(split$settings$workers==2L)
      short1 <- run(1L,FALSE,q)
      short2 <- run(2L,FALSE,q,splits)
      for (short in list(short1,short2)) {
        stopifnot(is.null(short$raw), all(is.na(short$queries$raw_partition)))
        check_same(reduced,short[final],"final-only",key)
      }
    }
    report[[key]] <- data.frame(case=d$id,algorithm=alg,objective=fx,merge=merge,
      seed=d$seed,starts=d$starts,iterations=d$iters,weights=d$mode,compact=compact,
      cap=d$cap,upper=d$limit,queries=length(q),as.list(test),stringsAsFactors=FALSE)
  }
  cat("passed",d$id,"\n")
}
if (baseline) {
  stopifnot(!file.exists(oldfile))
  saveRDS(reference,oldfile)
}
rows <- do.call(rbind,report)
write.table(rows,file.path(out,paste0(args,"-",tag,".tsv")),sep="\t",row.names=FALSE,quote=FALSE)
result <- list(version=target,phase=args,graphs=length(graphs),configurations=nrow(rows),
     weight_width=as.list(table(ifelse(rows$compact,"compact","wide"))),
     baseline_results_sha256=digest::digest(reference,algo="sha256"),
     query_count=sum(rows$queries),raw_intervals=sum(rows$raw_rows),final_intervals=sum(rows$final_rows),
     endpoint_queries=sum(rows$points),interior_point_intervals=sum(rows$isolated),
     filtered_queries=sum(rows$excluded),parallel_cases=if(baseline)0L else sum(rows$upper!="0"),
     opt_out_cases=if(target!="0.3.1.9079")nrow(rows) else 0L,
     complete_fields=fields,final_only_fields=final, passed=TRUE)
jsonlite::write_json(result,file.path(out,paste0(args,"-",tag,".json")),pretty=TRUE,auto_unbox=TRUE)
print(result)
