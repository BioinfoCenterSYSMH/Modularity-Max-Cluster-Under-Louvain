a <- commandArgs(TRUE)
ns <- loadNamespace("MML",lib.loc=a[1])
fn <- get("enumerate_parallel_cpp",ns)
z <- readRDS("D:/SUN/MML_Ozel_two_rounds_20261202/design/round10_audit/peel-small-oracle.rds")
Sys.setenv(MML_TEST_FORCE_PREFIX="1",MML_PREFIX_DONATION="1")
checked <- points <- internal_points <- accepted <- infinity <- 0
for (x in z) {
    q <- x$q
    if(!q$include_upper && q$upper!="Inf") next
    v <- do.call(fn, c(q[1:7],list(split_points=q$lower,r_max=q$upper,workers=4L)))
    if(!identical(v[names(x$expected)],x$expected)) stop("Four-table divergence in case ",checked+1)
    checked <- checked+1
    points <- points+as.integer(q$lower==q$upper)
    internal_points <- internal_points+as.integer(any(x$expected$intervals$lower==x$expected$intervals$upper))
    accepted <- accepted+as.integer(any(v$search_plan$scheduler$prefix_jobs_received>0))
    infinity <- infinity+as.integer(q$upper=="Inf")
}
jsonlite::write_json(list(cases=checked,point_queries=points,cases_with_singleton=internal_points,
   infinite_domains=infinity,cases_with_transfer=accepted),a[2],auto_unbox=TRUE,pretty=TRUE)
