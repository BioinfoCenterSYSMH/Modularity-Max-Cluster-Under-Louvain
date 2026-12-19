library(MML)
probe <- getFromNamespace("mml_resources", "MML")
for (refresh in c(TRUE, FALSE, TRUE)) {
    s <- probe(refresh = refresh)
    stopifnot(all(c("rss_mb", "peak_mb", "available_mb", "vector_free_mb",
                    "cores", "cgroup_free_mb", "physical_free_mb") %in% names(s)),
              !anyNA(unlist(s)), all(unlist(s) >= 0),
              s$peak_mb >= s$rss_mb, s$rss_known == (s$rss_mb > 0),
              s$vector_free_mb <= s$vector_limit_mb,
              is.finite(s$cores), s$cores >= 1L,
              s$cgroup_free_mb <= s$cgroup_limit_mb)
    bounds <- c("physical_free_mb", "commit_free_mb", "address_free_mb",
                "job_free_mb", "process_free_mb", "cgroup_free_mb")
    stopifnot(s$available_mb == min(unlist(s[bounds])))
}
