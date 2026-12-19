# Every run records elapsed times and the number of jobs each worker accepted.
# Validate those diagnostics for each run, then compare the stable result.
same_run_result <- function(left, right) {
    stable <- function(out) {
        scheduler <- out$settings$search_plan$scheduler
        if (identical(out$settings$louvain_engine, "simple")) {
            pool <- out$settings$search_plan$optional_memory
            stopifnot(identical(names(pool), c("limit_mib", "limit_bytes", "peak_bytes", "requests", "denials")),
                      pool$limit_bytes == pool$limit_mib * 1024^2,
                      pool$peak_bytes >= 0, pool$peak_bytes <= pool$limit_bytes,
                      pool$denials >= 0, pool$denials <= pool$requests)
            # Peak and counts depend on the relative progress of concurrent workers.
            out$settings$search_plan$optional_memory <- pool[c("limit_mib", "limit_bytes")]
        }
        workers <- out$settings$workers
        stopifnot(length(scheduler$worker_busy_seconds) == workers,
                  length(scheduler$branch_jobs) == workers,
                  length(scheduler$root_jobs) == workers,
                  all(scheduler$worker_busy_seconds >= 0),
                  all(scheduler$worker_busy_seconds <= scheduler$pool_wall_seconds + 0.001),
                  all(scheduler$branch_jobs >= 0), all(scheduler$root_jobs >= 0))
        out$settings$search_plan$scheduler <- list(mode = scheduler$mode, roots = sum(scheduler$root_jobs))
        out
    }
    identical(stable(left), stable(right))
}
