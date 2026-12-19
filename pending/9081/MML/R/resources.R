# Measure extra native headroom separately from the R vector heap. Native
# allocations are not charged to mem.maxVSize(). Only finite R heap limits need
# a GC query. OS and cgroup usage are read on every call, including within a run.
mml_resources <- local({
    cache <- new.env(parent = emptyenv())
    function(refresh = FALSE) {
        now <- unname(proc.time()[["elapsed"]])
        pid <- Sys.getpid()
        restart <- isTRUE(refresh) || !identical(cache$pid, pid)
        cache$pid <- pid
        if (restart || now - cache$cpu_time >= 5) {
            # Native worker ceilings include batch-system and check limits.
            # The caller handles R defaults for an unspecified worker count.
            methods <- c("system", "_R_CHECK_LIMIT_CORES_", "LSF", "PJM",
                         "PBS", "SGE", "Slurm")
            cache$cpus <- tryCatch(
                unname(parallelly::availableCores(methods = methods)),
                error = function(e) Inf)
            if (length(cache$cpus) != 1L || is.na(cache$cpus) || cache$cpus < 1)
                cache$cpus <- Inf
            cache$cpu_time <- now
        }
        limit <- mem.maxVSize()
        if (is.na(limit) || limit < 0) limit <- Inf
        free <- Inf
        if (is.finite(limit)) {
            if (restart || !identical(cache$limit, limit) ||
                now - cache$heap_time >= 0.5) {
                usage <- gc(verbose = FALSE, full = FALSE)
                cache$heap_used <- unname(usage["Vcells", "used"]) * 8 / 1048576
                cache$heap_time <- now
                cache$limit <- limit
            }
            free <- max(0, limit - cache$heap_used)
        }
        x <- memory_os_cpp()
        x$vector_limit_mb <- limit
        x$vector_free_mb <- free
        x$cores <- as.integer(max(1, min(x$cores, cache$cpus)))
        x
    }
})
