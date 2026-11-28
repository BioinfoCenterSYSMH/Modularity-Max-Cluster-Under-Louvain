library(SUNLouvainPath)

pair_graph <- function(loop_weight = 0, edge_weight = 1) {
    cells <- c("x", "y")
    counts <- Matrix::sparseMatrix(i = c(1L, 1L), j = 1:2, x = c(1, 1),
                                  dimnames = list("feature", cells))
    object <- SeuratObject::CreateSeuratObject(counts)
    graph <- Matrix::Matrix(matrix(c(loop_weight, edge_weight, edge_weight, loop_weight),
                                   2, dimnames = list(cells, cells)), sparse = TRUE)
    object[["RNA_snn"]] <- SeuratObject::as.Graph(as(graph, "generalMatrix"))
    object
}
run_path <- function(object, config, ...) {
    object <- suppressMessages(EnumerateLouvain(object, louvain_engine = "seurat",
        seurat.control = config, weights = "stored", ...))
    SeuratObject::Tool(object, slot = "SUNLouvainPath")
}
pair <- pair_graph()
# On two reciprocal arcs, the raw merge gain is 2-r. At equality
# with the native acceptance threshold 10/2^52, the two cells stay apart.
cut <- "4503599627370491/2251799813685248"
cfg <- list(algorithm = 4L, n.iter = 1L, random.seed = 1L, verbose = FALSE,
            resolution = c("0", "3/2", cut, "2", "100"))
raw_counts <- function(out) {
    vapply(out$queries$raw_partition,
           function(id) length(unique(out$raw$partitions[[id]])), integer(1), USE.NAMES = FALSE)
}
out <- run_path(pair, cfg, workers = 1L)
stopifnot(identical(raw_counts(out), c(1L, 1L, 2L, 2L, 2L)),
          any(out$raw$intervals$lower == cut),
          all(out$queries$status == "ok"),
          identical(levels(out$query_idents[[2L]]), "1"))

# Changing the magnitude of a positive input weight preserves support.
alias <- cfg
alias$algorithm <- "leiden"
alias$random.seed <- 0L
alias$modularity.fxn <- 2L
alias$n.start <- 1L
same <- run_path(pair_graph(edge_weight = 7/64), alias, workers = 2L,
                 split_points = c("1", cut))
stopifnot(identical(out$raw, same$raw), identical(out$queries, same$queries),
          same$settings$effective_seed == 1L, same$settings$effective_r_max == "Inf")

# With both loops, the merge gain is 2-2r. Both exact boundaries are
# distinguishable from their nearest round-number resolutions.
loop_cut <- "4503599627370491/4503599627370496"
cfg$resolution <- c("1/2", loop_cut, "1")
looped <- run_path(pair_graph(loop_weight = 0.25), cfg)
stopifnot(identical(raw_counts(looped), c(1L, 2L, 2L)),
          any(looped$raw$intervals$lower == loop_cut))
cfg$group.singletons <- FALSE
cfg$resolution <- "2"
pooled <- run_path(pair, cfg, r_max = 3, max_clusters = 1)
stopifnot(all(as.character(pooled$query_idents[[2L]]) == "singleton"),
          raw_counts(pooled) == 2L, pooled$scores$n_clusters == 1L)
cfg$group.singletons <- TRUE
filtered <- run_path(pair, cfg, r_max = 3, max_clusters = 1)
stopifnot(filtered$queries$status == "filtered_max_clusters", raw_counts(filtered) == 2L)

for (extra in list(list(leiden_method = "igraph"), list(leiden_objective_function = "CPM"),
                   list(initial.membership = 0:1), list(node.sizes = c(1, 1.5)))) {
    stopifnot(inherits(try(run_path(pair, c(cfg, extra)), silent = TRUE), "try-error"))
}
