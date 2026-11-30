nearest_overlap <- function(x, k, scale = 1) {
    nearest_jaccard_cpp(x, scale, k)
}

# Report error in the same binary64 representation as the returned sparse
# matrix. This preserves zero for an already matching Seurat SNN.
projection_error <- function(values, k, scale = 1, projected = NULL) {
    if (is.null(projected)) {
        t <- nearest_overlap(values, k, scale)
        projected <- t / (2 * k - t)
    }
    max(0, abs(values / scale - projected))
}

# For an exactly represented dictionary entry its inverse gives the unique
# nearest integer t. Compare canonical R doubles to confirm exact membership.
# Filter candidate k values on a failing weight, then test the smallest survivor
# against the entire dictionary. The common case needs only one or two filters.
exact_auto_k <- function(sorted, limit) {
    if (!length(sorted) || all(sorted == 1)) return(1L)
    if (length(sorted) > limit || sorted[1L] == 0) return(NA_integer_)
    candidates <- seq_len(limit)
    probe <- sorted[1L]
    repeat {
        t <- round((2 * candidates) * probe / (1 + probe))
        candidates <- candidates[t >= 1 & t / (2 * candidates - t) == probe]
        if (!length(candidates)) return(NA_integer_)
        k <- candidates[1L]
        t <- round((2 * k) * sorted / (1 + sorted))
        miss <- which(t < 1 | t / (2 * k - t) != sorted)
        if (!length(miss)) return(k)
        probe <- sorted[miss[1L]]
    }
}

auto_encoding <- function(values, k) {
    limit <- 65536L
    small_limit <- 128L
    scale <- max(1, values)
    if (is.null(k)) {
        sorted <- sort(unique(values))
        # Stored Seurat weights can be rounded copies of exact fractions.
        # When scaling is needed, recover exact equalities of the raw ratios.
        k <- if (scale == 1) exact_auto_k(sorted, limit) else scaled_exact_k_cpp(sorted, scale, limit)
        selection <- "exact_match"
        if (is.na(k)) {
            k <- minimax_jaccard_cpp(sorted, scale, small_limit)
            selection <- "minimax"
        }
    } else {
        if (!typeof(k) %in% c("integer", "double") || is.object(k) || !is.null(dim(k)) ||
            length(k) != 1L || !is.finite(k) || k < 1 || k != floor(k)) {
            stop("k must be a positive integer.", call. = FALSE)
        }
        k <- as.integer(min(k, limit))
        selection <- "supplied"
    }
    t <- nearest_overlap(values, k, scale)
    projected <- t / (2 * k - t)
    error <- projection_error(values, k, scale, projected)
    list(k = k, overlap = t, projected = projected,
         settings = list(k_limit = limit, initial_k_limit = small_limit, selection = selection,
                         k_used = k, scale = scale,
                         max_scaled_error = error, max_abs_change = max(0, abs(values - projected))))
}

auto_sparse_graph <- function(g, edges, diagonal) {
    loops <- which(diagonal > 0)
    Matrix::sparseMatrix(i = c(edges$i, edges$j, loops), j = c(edges$j, edges$i, loops),
                         x = c(edges$x, edges$x, rep.int(1, length(loops))),
                         dims = dim(g), dimnames = dimnames(g))
}
