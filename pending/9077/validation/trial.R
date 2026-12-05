a <- commandArgs(TRUE)
# lib, graph, lo, hi, mode, workers, write-reference-or-path, result
.libPaths(c(a[1], .libPaths()))
loadNamespace("MML")
g <- readRDS(a[2])
base <- g[c("n","i","j","type","values","overlap","k")]
if (a[5]=="serial") {
  f <- getFromNamespace("enumerate_interval_cpp","MML")
  args <- c(base, list(lower=a[3],upper=a[4],include_upper=TRUE))
} else {
  f <- getFromNamespace("enumerate_parallel_cpp","MML")
  args <- c(base,list(split_points=a[3],r_max=a[4],workers=as.integer(a[6])))
}
t <- proc.time(); r <- do.call(f,args); t <- proc.time()-t
four <- r[c("membership","scores","recommendation","intervals")]
if(a[5]=="serial") {
  stopifnot(!file.exists(a[7])); saveRDS(four, a[7], compress=FALSE)
} else { stopifnot(identical(four,readRDS(a[7]))) }
z <- list(version=as.character(packageVersion("MML")),elapsed=unname(t[3]),
      cpu=unname(t[1]+t[2]),workers=as.integer(a[6]),lo=a[3],hi=a[4],
      partitions=ncol(four$membership),segments=nrow(four$intervals),
      prefix=Sys.getenv("MML_PREFIX_DONATION"),forced=Sys.getenv("MML_TEST_FORCE_PREFIX"),
      scheduler=r$search_plan$scheduler,reference_md5=unname(tools::md5sum(a[7])))
jsonlite::write_json(z,a[8],auto_unbox=TRUE,digits=10,pretty=TRUE)
