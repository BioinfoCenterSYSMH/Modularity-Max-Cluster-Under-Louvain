args <- commandArgs(TRUE)
.libPaths(c("D:/SUN/MML_beta_publish_20261207/lib",.libPaths()))
suppressPackageStartupMessages({library(Rcpp);library(MML);library(Matrix);library(Seurat)})
base <- "D:/SUN/MML_grid_challenge_20261212"
fit <- readRDS(file.path(base,"trialOrg/organoid/fit.rds"))
g <- readRDS(file.path(base,"organoid/source.rds"))$g
U <- summary(drop0(triu(as(g,"dgCMatrix"),1)))
w <- unique(U$x)
inp <- list(n=nrow(g),i=U$i,j=U$j,type=match(U$x,w),values=w,overlap=round(40*w/(1+w)),k=20L)
dyn.load("D:/SUN/MML_application_cases_20261210/local_r1_2/build/pbmc_trace.dll")
h <- .Call("app_init",inp)
canon <- function(v) match(v,unique(v))
ref_result <- function(raw) MML:::seurat_results_cpp(inp$n,U$i,U$j,inp$type,w,inp$overlap,20L,
    raw$membership,raw$intervals,TRUE,0L,character(),"Inf",1L,function(size)
    withr::with_seed(1L,sample.int(size,1L),.rng_kind="Mersenne-Twister",
    .rng_normal_kind="Inversion",.rng_sample_kind="Rejection"))
raw <- .Call("app_slice",h,inp$n,"381/100","381/100",100L,TRUE)
old <- canon(ref_result(raw)$membership[,1])
candidate <- canon(fit$partitions$P260)
set.seed(1L)
native <- canon(FindClusters(g,resolution=381/100,algorithm=1,modularity.fxn=1,n.start=10,
   n.iter=10,random.seed=0,group.singletons=TRUE,verbose=FALSE)[[1]])
nat_raw <- canon(Seurat:::RunModularityClusteringCpp(g,1,381/100,1,10,10,0,FALSE,""))
stopifnot(identical(old,candidate),identical(native,canon(fit$partitions$P258)))
q <- subset(fit$intervals,partition=="P238")
old_span <- ref_result(.Call("app_slice",h,inp$n,q$lower,q$upper,20000L,TRUE))
ids <- c("P237","P238","P239")
stopifnot(nrow(old_span$intervals)==3)
for(j in 1:3)stopifnot(identical(canon(old_span$membership[,old_span$intervals$partition[j]]),canon(fit$partitions[[ids[j]]])))
stopifnot(identical(old_span$intervals$lower_closed,c(TRUE,FALSE,TRUE)),
          identical(old_span$intervals$upper_closed,c(TRUE,FALSE,TRUE)),
          identical(old_span$intervals$lower,c(q$lower,q$lower,q$upper)),
          identical(old_span$intervals$upper,c(q$lower,q$upper,q$upper)))
jsonlite::write_json(list(query="381/100",old_exact_equals_new=TRUE,old_exact_equals_native=identical(old,native),
  raw_optimizer_equal_to_native=identical(canon(raw$membership[,1]),nat_raw),exact_id="P260",native_id="P258",
  P238=list(lower=q$lower,upper=q$upper,lower_closed=FALSE,upper_closed=FALSE,verified_all_320_members=TRUE,
            endpoint_partitions=ids[c(1,3)])),args[1],pretty=TRUE,auto_unbox=TRUE)
