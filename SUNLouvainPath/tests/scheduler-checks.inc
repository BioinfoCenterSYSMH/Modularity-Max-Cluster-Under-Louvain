# Every run records elapsed times and the number of jobs each worker accepted.
# Validate those diagnostics for each run, then compare the stable result.
same_run_result <- function(left, right) {
    stable <- function(out) {
        scheduler <- out$settings$search_plan$scheduler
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
