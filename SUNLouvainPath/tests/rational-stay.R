# Two identical non-matching components exercise composition, worker merging,
# and the copy made when an explicit cap retains all results in the range.
library(SUNLouvainPath)
pairs <- t(combn(1:6, 2))
left <- c(pairs[, 1], 6L, 7L)
right <- c(pairs[, 2], 7L, 8L)
types <- c(rep(1L, nrow(pairs)), 2L, 2L)
scan <- function(cap, workers) {
    SUNLouvainPath:::enumerate_capped_parallel_cpp(16L, c(left, left + 8L),
        c(right, right + 8L), rep(types, 2), c(1, 1/5), c(3, 1), 3L,
        c("3", "4", "5"), "7", workers, cap)
}
uncapped <- scan(0L, 4L)
capped <- scan(15L, 4L)
serial <- scan(15L, 1L)
counts <- c("root_threshold_stays", "root_multicell_stays")
stopifnot(all(counts %in% names(uncapped$search_plan)),
          all(unlist(uncapped$search_plan[counts]) > 0),
          identical(uncapped$search_plan[counts], capped$search_plan[counts]),
          identical(capped$search_plan[counts], serial$search_plan[counts]),
          identical(capped$membership, serial$membership),
          identical(capped$intervals, serial$intervals),
          identical(capped$scores, serial$scores),
          identical(capped$recommendation, serial$recommendation))
