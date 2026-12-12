# Supplement seurat-parity.R with larger synthetic graphs. Use the same
# environment variables, scratch directory and baseline/candidate arguments.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L, args %in% c("baseline","candidate"))
baseline <- args=="baseline"
where <- normalizePath(Sys.getenv("MML_TEST_LIB"),winslash="/",mustWork=TRUE)
out <- Sys.getenv("MML_TEST_OUTPUT",".")
if (!dir.exists(out)) dir.create(out, recursive=TRUE)
target <- if (baseline) "0.3.1.9079" else Sys.getenv("MML_TEST_VERSION","0.3.1.9080")
.libPaths(c(where,.libPaths()))
suppressPackageStartupMessages({library(MML);library(SeuratObject);library(Matrix)})
stopifnot(identical(as.character(packageVersion("MML")),target),
          identical(normalizePath(find.package("MML")),normalizePath(file.path(where,"MML"))))
oldfile <- file.path(out,"hierarchy-reference-9079.rds")
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(12089079)
# Every row picks k neighbors from a local group, a larger group or the whole graph.
# The expected local membership is never supplied to the clustering algorithm.
snn <- function(n,k,local,regional) {
  ids <- seq_len(n)
  near <- matrix(0L,n,n)
  for (i in ids) {
    l <- ids[(ids-1L)%/%16L==(i-1L)%/%16L]
    r <- ids[(ids-1L)%/%32L==(i-1L)%/%32L]
    chosen <- c(i, sample(setdiff(l,i),local-1L))
    chosen <- c(chosen,sample(setdiff(r,chosen),regional))
    chosen <- c(chosen,sample(setdiff(ids,chosen),k-local-regional))
    near[i,chosen] <- 1L
  }
  stopifnot(all(rowSums(near)==k))
  x <- tcrossprod(near)
  y <- x/(2*k-x)
  y[y<=1/15] <- 0
  y
}
blocks <- function(n) {
  ids <- seq_len(n)-1L
  w <- matrix(0,n,n)
  for (size in c(2L,4L,8L,16L,32L))
    w <- w + 2^(6L-as.integer(log2(size)))*outer(ids%/%size,ids%/%size,"==")
  w[cbind(ids+1L,(ids+1L)%%n+1L)] <- w[cbind(ids+1L,(ids+1L)%%n+1L)]+1
  y <- (w+t(w))/256
  # Isolates exercise the sequential assignment and random tie rule.
  y[n,] <- y[,n] <- y[n-1L,] <- y[,n-1L] <- 0
  y
}
cases <- list(
  nested=list(w=blocks(64L),k=NULL,cap=7L,starts=5L,seed=-901L,upper="Inf"),
  medium=list(w=snn(96L,12L,6L,3L),k=12L,cap=4L,starts=4L,seed=431L,upper="7/5"),
  larger=list(w=snn(160L,20L,12L,6L),k=20L,cap=9L,starts=10L,seed=0L,upper="1/5")
)
fields <- c("partitions","intervals","scores","recommendation","queries","query_idents","raw")
evidence <- list()
reference <- if(baseline)list() else readRDS(oldfile)
for(id in names(cases)){
  d <- cases[[id]]
  n <- nrow(d$w)
  cells <- paste0("V",seq_len(n))
  dimnames(d$w) <- list(cells,cells)
  obj <- CreateSeuratObject(Matrix(1,1,n,sparse=TRUE,dimnames=list("gene",cells)))
  obj[["RNA_snn"]] <- as.Graph(as(Matrix(d$w,sparse=TRUE),"generalMatrix"))
  for(a in 1:2)for(f in 1:2) {
    key <- paste(id,a,f,sep="_")
    ctl <- list(algorithm=a,modularity.fxn=f,random.seed=d$seed,n.start=d$starts,n.iter=10L,
      group.singletons=(a==f),resolution=c("0","1/64","1/32","1/12","1/7","1/3","1","7/5","2","5","1000"),
      verbose=FALSE,keep.raw=TRUE)
    call_one <- function(w,keep,legacy=FALSE) {
      ctl$keep.raw <- keep
      if (legacy) ctl$accelerate <- FALSE
      split <- if(w==1L) numeric() else c("1/64","1/32","1/12","1/7","1/3","7/5","2")
      old_rng <- .Random.seed
      fit <- MMLResults(suppressMessages(EnumerateLouvain(obj,graph="RNA_snn",k=d$k,
                 weights=if(is.null(d$k))"stored" else "jaccard", max_clusters=d$cap,r_max=d$upper,
                 workers=w,split_points=split,louvain_engine="seurat",seurat.control=ctl)))
      stopifnot(identical(.Random.seed,old_rng),fit$settings$workers==w)
      fit
    }
    one <- call_one(1L,TRUE)
    if(baseline)reference[[key]] <- one[fields] else {
      two <- call_one(2L,TRUE)
      brief <- call_one(2L,FALSE)
      expected <- reference[[key]]
      stopifnot(identical(one[fields],expected),identical(two[fields],expected))
      if (target!="0.3.1.9079") {
        legacy <- call_one(1L,TRUE,TRUE)
        stopifnot(identical(legacy[fields],expected))
      }
      expected$raw <- NULL
      expected$queries$raw_partition[] <- NA_character_
      stopifnot(is.null(brief$raw),identical(brief[fields[-7]],expected))
    }
    evidence[[key]] <- list(n=n,edges=sum(d$w[upper.tri(d$w)]>0),seed=d$seed,starts=d$starts,
      cap=d$cap,singletons=ctl$group.singletons,objective=f,algorithm=a,
      intervals=nrow(one$intervals),raw_intervals=nrow(one$raw$intervals),
      partitions=nrow(one$scores),raw_labelings=ncol(one$raw$partitions)-1L,
      plan=one$settings$search_plan)
    cat("passed",key,nrow(one$raw$intervals),nrow(one$intervals),"\n")
  }
}
if (baseline) {
  stopifnot(!file.exists(oldfile))
  saveRDS(reference,oldfile)
}
summary <- list(version=target,phase=args,graphs=length(cases),configurations=length(reference),
  baseline_results_sha256=digest::digest(reference,algo="sha256"),
  opt_out_cases=if(target!="0.3.1.9079")length(reference) else 0L,
  complete_fields=fields,final_only_fields=fields[-7],passed=TRUE,cases=evidence)
jsonlite::write_json(summary,file.path(out,paste0(args,"-hierarchy.json")),pretty=TRUE,auto_unbox=TRUE,digits=NA)
