a <- commandArgs(TRUE)
baseline <- a[1]=="reference"
ns <- loadNamespace("MML",lib.loc=a[2])
fn <- get("enumerate_capped_parallel_cpp",ns)
z <- readRDS("D:/SUN/MML_Ozel_two_rounds_20261202/design/round10_audit/peel-small-oracle.rds")
Sys.setenv(MML_TEST_FORCE_PREFIX="1",MML_PREFIX_DONATION="1")
unique_graph <- !duplicated(vapply(z,function(x)digest::digest(x$q[1:7]),""))
zs <- head(z[unique_graph],32)
out <- list(); hits <- 0L
for(x in zs) for(cap in c(0L,1L,3L,7L)) {
   actual <- do.call(fn,c(x$q[1:7],list(split_points=character(),r_max="Inf",
                     workers=if(baseline) 1L else 4L,max_clusters=cap)))
   hits <- hits+as.integer(any(actual$search_plan$scheduler$prefix_jobs_received>0))
   out[[length(out)+1L]] <- actual[c("membership","intervals","scores","recommendation")]
}
if(baseline) {stopifnot(!file.exists(a[3]));saveRDS(out,a[3])} else {
   stopifnot(identical(out,readRDS(a[3])))
   jsonlite::write_json(list(graphs=length(zs),cases=length(out),caps=c(0,1,3,7),
      upper="Inf",with_transfer=hits),a[4],auto_unbox=TRUE,pretty=TRUE)
}
