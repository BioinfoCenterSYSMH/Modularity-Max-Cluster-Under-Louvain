library(MML)
source("wide-cases.inc", local = TRUE)
stopifnot(identical(wide_cases(MML:::enumerate_interval_cpp), readRDS("wide-beta13.rds")))

# Native callers can submit an unsorted triangle and repeat edges. Doubling
# every weight leaves the reachable partitions, cuts and classical Q invariant.
left <- c(1L, 2L, 1L, 3L, 2L, 4L)
right <- c(2L, 3L, 4L, 4L, 5L, 5L)
type <- c(1L, 2L, 2L, 1L, 2L, 1L)
scan_edges <- function(indices) {
    MML:::enumerate_interval_cpp(5L, left[indices], right[indices], type[indices],
        c(1, 1/5), c(3, 1), 3L, "0", "Inf", FALSE)[
            c("membership", "intervals", "scores", "recommendation")]
}
reference <- scan_edges(seq_along(type))
scrambled <- c(2L, 4L, 1L, 5L, 3L, 6L)
stopifnot(identical(reference, scan_edges(scrambled)),
          identical(reference, scan_edges(c(scrambled, rev(scrambled)))))
