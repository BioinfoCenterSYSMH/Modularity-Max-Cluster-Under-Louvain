library(SUNLouvainPath)
source("scheduler-checks.inc")

make_graph <- function(n, i, j, weight, diagonal = numeric(n)) {
    cells <- paste0("c", seq_len(n))
    graph <- Matrix::sparseMatrix(i = c(i, j, seq_len(n)), j = c(j, i, seq_len(n)),
        x = c(weight, weight, diagonal), dims = c(n, n), dimnames = list(cells, cells))
    counts <- Matrix::sparseMatrix(i = rep(1L, n), j = seq_len(n), x = rep(1, n),
                                   dimnames = list("feature", cells))
    object <- SeuratObject::CreateSeuratObject(counts)
    object[["RNA_snn"]] <- SeuratObject::as.Graph(Matrix::drop0(graph))
    object
}
run <- function(object, ...) {
    fitted <- suppressMessages(EnumerateLouvain(object, workers = 1L, split_points = numeric(), ...))
    stopifnot(identical(fitted@graphs, object@graphs))
    SeuratObject::Tool(fitted, slot = "SUNLouvainPath")
}

# A brute-force oracle computes every edge-to-fraction distance for every candidate k.
# The first minimum in ascending order resolves both exact ties.
reference_graph <- function(g, candidates) {
    w <- as.matrix(g)
    edges <- upper.tri(w) & w > 0
    original <- w[edges]
    scale <- max(c(1, original))
    relative <- original / scale
    project <- function(k) {
        t <- seq_len(k)
        values <- t / (2 * k - t)
        vapply(relative, function(x) values[which.min(abs(x - values))], numeric(1))
    }
    errors <- vapply(candidates, function(k) max(c(0, abs(project(k) - relative))), numeric(1))
    best <- which.min(errors)
    fitted <- project(candidates[best])
    m <- matrix(0, nrow(w), ncol(w), dimnames = dimnames(w))
    m[edges] <- fitted
    m <- m + t(m)
    diag(m) <- as.numeric(diag(w) > 0)
    list(graph = m, k = candidates[best], scale = scale, count = length(original),
         changed = sum(fitted != original), error = max(c(0, abs(fitted - original))),
         scaled_error = errors[best])
}
check_conversion <- function(object, result, candidates, selection = NULL) {
    expected <- reference_graph(object[["RNA_snn"]], candidates)
    checks <- result$settings$auto_weights
    scalars <- c("k_limit", "initial_k_limit", "k_used", "edge_count", "scale", "changed_edges",
                 "max_abs_change", "max_scaled_error")
    stopifnot(inherits(result$auto_graph, "sparseMatrix"),
              identical(as.matrix(result$auto_graph), expected$graph),
              all(scalars %in% names(checks)), all(lengths(checks[scalars]) == 1L),
              checks$k_limit == 65536L, checks$initial_k_limit == 128L,
              checks$k_used == expected$k,
              checks$edge_count == expected$count, checks$scale == expected$scale,
              checks$changed_edges == expected$changed, checks$max_abs_change == expected$error,
              checks$max_scaled_error == expected$scaled_error,
              is.null(selection) || identical(checks$selection, selection))
    invisible(expected)
}

# This distribution has a minimax optimum at 93 and a sum-of-errors optimum at 115.
# A duplicated edge class, a missing edge, mixed diagonals, and a scale > 1
# establish what contributes to the reported edge counts and distances.
values <- 8 * c(.08, .17, .23, .44, .618, .9, 1, .23)
input <- make_graph(5L, c(1,1,1,1,2,2,2,3), c(2,3,4,5,3,4,5,4),
                    values, c(0, 0.25, 6, 30, 1))
out <- run(input)
stopifnot(check_conversion(input, out, 1:128, "minimax")$k == 93L)
stopifnot(same_run_result(out, run(input, weights = "auto")))

# The compact returned graph reproduces the complete path and exact scores.
# Include raw, singleton-grouped, and requested results for all Seurat algorithms.
paths <- c("partitions", "intervals", "scores", "recommendation")
replay <- input
replay[["RNA_snn"]] <- SeuratObject::as.Graph(out$auto_graph)
exact <- run(replay, weights = "jaccard", k = 93L)
stopifnot(identical(exact[paths], out[paths]))
for (algorithm in c(1L, 2L, 4L)) {
    control <- list(algorithm = algorithm, n.iter = 2L, n.start = 1L,
                    random.seed = 1L, verbose = FALSE, resolution = c(0, "4/5", 1))
    auto <- run(input, louvain_engine = "seurat", seurat.control = control)
    strict <- run(replay, louvain_engine = "seurat", seurat.control = control,
                  weights = "jaccard", k = 93L)
    outputs <- c(paths, "raw", "queries", "query_idents")
    check_conversion(input, auto, 1:128)
    stopifnot(identical(auto[outputs], strict[outputs]))
}
overridden <- run(input, weights = "stored", louvain_engine = "seurat",
                  seurat.control = list(algorithm = 1L, weights = "auto", k = 3L,
                                        n.start = 1L, n.iter = 1L, verbose = FALSE))
check_conversion(input, overridden, 3L)

# At k=3 the 1/2 and 1 weights meet exactly at 3/4. Linear nearest weight
# differs from rounding the analytically inverted overlap at 0.74.
midpoint <- make_graph(4L, c(1,1,1,2), c(2,3,4,3),
                       c(.75, .75 + 2^-53, .75 - 2^-53, .74))
out <- run(midpoint, k = 3L)
check_conversion(midpoint, out, 3L)
stopifnot(out$auto_graph[1,2] == .5, out$auto_graph[1,3] == 1,
          out$auto_graph[1,4] == .5, out$auto_graph[2,3] == .5)
collapsed <- midpoint
collapsed[["RNA_snn"]] <- SeuratObject::as.Graph(out$auto_graph)
stopifnot(identical(out[paths], run(collapsed, weights = "jaccard", k = 3L)[paths]))

# At k=7 the exact midpoint of 1/6 and 3/11 is 29/132. Its closest
# binary64 is below the mathematical midpoint by 1/1188950301625810944.
# The next binary64 value is above. Distances to rounded grid entries
# alone would put the first observation in the wrong neighborhood.
near <- 29/132
roundoff <- make_graph(3L, c(1,2), c(2,3), c(near, near + 2^-55))
out <- run(roundoff, k = 7L)
stopifnot(out$auto_graph[1,2] == 1/6, out$auto_graph[2,3] == 3/11,
          out$settings$auto_weights$k_used == 7L)

# The exact value 1/10 admits multiple dictionaries; the smallest is 11
# even on a three-cell graph. Large supplied k is capped at the package limit.
decimal <- make_graph(3L, 1L, 2L, .1)
out <- run(decimal)
stopifnot(check_conversion(decimal, out, 1:128)$k == 11L)
check_conversion(decimal, run(decimal, k = 100000L), 65536L)
override <- run(decimal, weights = "stored", simple.control = list(weights = "auto", k = 3L))
check_conversion(decimal, override, 3L)

# Without supplied k, the exact recovery pass finds k=257 before approximating.
# Explicit Jaccard can also use a supplied construction k above the auto limit.
large_k <- make_graph(2L, 1L, 2L, 1 / 513)
check_conversion(large_k, run(large_k), 257L, "exact_match")
joint <- make_graph(3L, c(1,2), c(2,3), c(1/513, .5))
check_conversion(joint, run(joint), 771L)
# These edges individually admit k=257 and k=263. Their least common
# compatible k is 67,591, which exceeds the fixed auto cap.
incompatible <- make_graph(3L, c(1,2), c(2,3), c(1/513, 1/525))
check_conversion(incompatible, run(incompatible), 1:128)
strict <- run(large_k, weights = "jaccard", k = 257L * 300L)
stopifnot(strict$settings$k_used == 257L * 300L, strict$settings$weight_model == "jaccard",
          inherits(try(run(large_k, weights = "jaccard", k = 3L), silent = TRUE), "try-error"),
          run(large_k, weights = "stored")$settings$weight_model == "stored")

# A supplied k=2 fixes the only possible positive weights to 1/3 and 1.
# A weight near the middle of that gap is returned with its full error.
coarse <- make_graph(3L, c(1,2), c(2,3), c(2/3, 2^-1074))
out <- run(coarse, k = 2L)
check_conversion(coarse, out, 2L, "supplied")
stopifnot(out$settings$k_used == 2L, out$settings$auto_weights$max_scaled_error > .33,
          out$auto_graph[2,3] == 1/3, !"auto_tolerance" %in% names(formals(EnumerateLouvain)))

# When many distinct weights share a short dictionary, the minimax pass checks
# only observations next to its midpoints. Compare that shortcut to all pairs.
for (k in 1:8) {
    t <- seq_len(k)
    grid <- t / (2 * k - t)
    mid <- (grid[-1L] + grid[-k]) / 2
    probes <- sort(unique(c(seq(.001, .999, length.out = 40), grid, mid, mid - 2^-53, mid + 2^-53)))
    chosen <- SUNLouvainPath:::nearest_overlap(probes, k)
    distances <- abs(probes - grid[chosen])
    stopifnot(SUNLouvainPath:::projection_error(probes, k) == max(distances))
}

# A normalized tiny value can underflow to zero. The original positive edge
# must survive projection and retain its sparse position.
extreme <- make_graph(3L, c(1,2), c(2,3), c(2^-1074, .Machine$double.xmax))
out <- run(extreme)
check_conversion(extreme, out, 1:128)
stopifnot(out$auto_graph[1,2] == 1 / 255, out$auto_graph[1,3] == 0)
check_conversion(extreme, run(extreme, k = 2L), 2L)
empty <- make_graph(3L, integer(), integer(), numeric(), c(0, 0.25, 2))
check_conversion(empty, run(empty), 1:128)
for (invalid in list(-1, Inf, NA_real_)) {
    invalid_graph <- make_graph(2L, 1L, 2L, invalid)
    stopifnot(inherits(try(run(invalid_graph), silent = TRUE), "try-error"))
}

# Normalization in exact arithmetic places 7/15 exactly between overlaps
# 2 and 3 of the k=4 table. Rounding 7/15 to binary64 first favors 3.
boundary <- make_graph(3L, c(1,2), c(2,3), c(7,15))
fixed <- run(boundary, k = 4L)
stopifnot(fixed$auto_graph[1,2] == 1/3, fixed$auto_graph[2,3] == 1)

# For this stored value the exact maximum distance at k=127 exceeds the
# distance at k=128 by 11969/37190365434855366328320. Rounded errors tie.
very_close <- make_graph(3L, c(1,2), c(2,3), c(0.003937068898705727, 1-2^-53))
best <- run(very_close)
stopifnot(best$settings$auto_weights$selection == "minimax",
          best$settings$auto_weights$k_used == 128L, best$auto_graph[1,2] == 1/255)

# Several dictionaries attain the same mathematical minimax error. The
# smallest of the tied sizes, k=3, exactly encodes the 1/2 edge.
ties <- run(make_graph(3L, c(1,2), c(2,3), c(.5, 1-2^-53)))
stopifnot(ties$settings$auto_weights$selection == "minimax",
          ties$settings$auto_weights$k_used == 3L)
