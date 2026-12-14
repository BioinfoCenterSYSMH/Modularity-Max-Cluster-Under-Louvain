# Powers of two have exact binary64 representations. Scaling these inputs
# to integers places the total on both sides of the 64- and 128-bit limits.
wide_cases <- function(scan) {
    left <- c(1L, 1L, 1L, 2L, 2L, 2L, 3L, 3L, 4L, 5L, 5L, 6L, 7L)
    right <- c(2L, 3L, 8L, 3L, 5L, 6L, 4L, 7L, 5L, 6L, 7L, 7L, 8L)
    types <- c(1L, 2L, 4L, 1L, 3L, 2L, 3L, 4L, 1L, 3L, 1L, 2L, 1L)
    tests <- lapply(c(58L, 62L, 83L, 119L, 125L, 188L), function(bits) {
        weights <- c(1, 2^-10, 2^-47, 2^-bits)
        public <- c("membership", "intervals", "scores", "recommendation")
        get_result <- function(lo, hi, closed = TRUE) {
            scan(8L, left, right, types, weights, numeric(), 0L, lo, hi, closed)[public]
        }
        all <- get_result("0", "Inf", FALSE)
        cuts <- unique(all$intervals$lower)
        stopifnot(length(cuts) > 1L)
        at_cut <- get_result(cuts[[2L]], cuts[[2L]])
        before_cut <- get_result("0", cuts[[2L]], FALSE)
        # Two valid resolutions on either side of 1, with much wider exact
        # numerators/denominators than any edge or total in this test.
        digits <- 90L
        ten <- paste0("1", strrep("0", digits))
        low <- paste0(strrep("9", digits), "/", ten)
        high <- paste0("1", strrep("0", digits - 1L), "1/", ten)
        narrow <- get_result(low, high)
        list(all = all, at_cut = at_cut, before_cut = before_cut, narrow = narrow)
    })
    names(tests) <- c("exp58", "exp62", "exp83", "exp119", "exp125", "exp188")
    tests
}
