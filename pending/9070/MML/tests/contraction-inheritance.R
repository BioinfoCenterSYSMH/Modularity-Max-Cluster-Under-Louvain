# This fixture checks the original scanner's positive internal skip counters.
# Keep the original assertions and restore the caller's environment when sourced.
(function() {
saved_master <- Sys.getenv("MML_CERT_BLOCKS", unset = NA_character_)
on.exit(if (is.na(saved_master)) Sys.unsetenv("MML_CERT_BLOCKS") else
    Sys.setenv(MML_CERT_BLOCKS = saved_master), add = TRUE)
Sys.setenv(MML_CERT_BLOCKS = "0")

library(MML)

scan_cpp <- MML:::enumerate_capped_parallel_cpp
scan <- function(graph, upper, splits, cap = 0L) {
    do.call(scan_cpp, c(graph, list(split_points = splits, r_max = upper,
        workers = 2L, max_clusters = cap)))
}

# Frozen expectations from Beta 7's exact trajectory scanner with its three
# optimizations disabled. Each fixture first attains its maximum at a closed
# left endpoint and every listed interval has a different partition.
check_path <- function(x, members, bounds, last_closed, scores, best) {
    intervals <- x$intervals
    ids <- seq_along(scores)
    rec <- x$recommendation
    stopifnot(identical(x$membership, members),
              identical(intervals$partition, ids),
              identical(intervals$lower, head(bounds, -1L)),
              identical(intervals$upper, tail(bounds, -1L)),
              all(intervals$lower_closed),
              identical(intervals$upper_closed, c(rep(FALSE, length(ids) - 1L), last_closed)),
              identical(x$scores$modularity_exact, scores),
              identical(which(x$scores$is_max), best),
              identical(rec$status, "minimum_attained"),
              identical(rec$partition, best),
              identical(rec$recommended_resolution, bounds[best]),
              identical(rec$infimum, bounds[best]),
              identical(rec$representative_resolution, bounds[best]),
              identical(rec$representative_partition, best))
}
graph_input <- function(n, i, j, weight, k = 0L, overlap = numeric()) {
    types <- unique(weight)
    list(n = n, i = as.integer(i), j = as.integer(j), type = match(weight, types),
         values = types, overlap = if (k) overlap[match(types, weight)] else numeric(), k = k)
}

# At r=2 the fine partition is {1,5}, {2,3}, {4,9}, {6}, {7,8}.
# Unit {4,9}, which has no edge to cell 6, moves into {7,8} before
# cell 6 is visited. Its membership changes the volume of one of cell 6's
# targets but leaves all the incident edge sums of cell 6 unchanged.
nonlocal_move <- graph_input(9L,
    c(1,1,1,1,1,2,2,2,4,4,4,5,5,6,7,8),
    c(2,3,4,5,6,3,5,6,7,8,9,6,8,8,8,9),
    c(8,2,1,8,2,7,3,5,2,6,8,4,5,3,5,5))
ranges <- c("1/2", "185/112")
nonlocal_path <- scan(nonlocal_move, "2", ranges)
check_path(nonlocal_path,
           cbind(rep(1L, 9), c(1L,1L,1L,2L,1L,1L,2L,2L,2L),
                 c(1L,2L,2L,3L,1L,2L,3L,3L,3L), c(1L,2L,2L,3L,1L,4L,3L,3L,3L)),
           c("0", "444/1769", "1406/943", "185/112", "2"), TRUE,
           c("0", "3975/10952", "3049/10952", "2757/10952"), 2L)

# At large resolution many old units survive as singletons. This connected,
# non-matching graph requires the inheritance code to produce actual skips.
star <- graph_input(7L, c(1,2,2,2,2,2), c(2,3,4,5,6,7), c(12,1,1,1,1,1))
star_path <- scan(star, "Inf", c("1", "9/5"))
star_members <- vapply(1:7, function(groups) c(rep(1L, 7L - groups), seq_len(groups)), integer(7))
check_path(star_path, star_members,
           c("0", "34/33", "17/16", "34/31", "17/15", "34/29", "2", "Inf"), FALSE,
           c("0", "-1/578", "-3/578", "-3/289", "-5/289", "-15/578", "-219/578"), 1L)
stopifnot(star_path$search_plan$inherited_stays > 0,
          star_path$search_plan$inheritance_candidates >= star_path$search_plan$inherited_stays)

# An interleaved disconnected Jaccard graph with a point-only solution at
# the included upper endpoint. Splits share the visit tie and exact cut.
overlap <- c(2,3,1,1,2,2,1,1,2,1,1,2,1,2,3)
point_graph <- graph_input(9L,
    c(1,1,1,1,1,3,3,3,3,4,4,4,6,8,2),
    c(3,4,6,8,9,4,6,8,9,6,8,9,8,9,7), overlap/(6-overlap), 3L, overlap)
point_members <- cbind(c(1L,2L,1L,1L,3L,1L,2L,1L,1L), c(1L,2L,1L,1L,3L,1L,2L,4L,4L),
                       c(1L,2L,3L,1L,4L,5L,2L,3L,3L))
point_bounds <- c("0", "2944/2475", "128/95", "128/95")
point_scores <- c("135/512", "1691/8192", "85/512")
for (cap in c(0L, 4L, 5L)) {
    found <- scan(point_graph, "128/95", c("1/8", "2944/2475"), cap)
    n <- if (cap == 4L) 2L else 3L
    check_path(found, point_members[, seq_len(n)], point_bounds[seq_len(n + 1L)],
               cap != 4L, point_scores[seq_len(n)], 1L)
}

})()
