# Rscript installed_examples.R <local library with the Beta 10 Windows binary>
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
.libPaths(c(normalizePath(args[[1]]), .libPaths()))
suppressPackageStartupMessages(library(SUNLouvainPath))
stopifnot(as.character(packageVersion("SUNLouvainPath")) == "0.3.1.9010")
for (dataset in c("ten_cells", "hesc")) {
    fixture <- function(type) readRDS(system.file("extdata", paste0(dataset, "_", type, ".rds"),
                                                  package = "SUNLouvainPath", mustWork = TRUE))
    input <- fixture("graph")
    expected <- fixture("expected")
    cells <- input$cells
    idx <- seq_along(cells)
    w <- input$overlap / (2 * input$k - input$overlap)
    graph <- Matrix::sparseMatrix(i = c(input$i, input$j, idx), j = c(input$j, input$i, idx),
                                  x = c(w, w, input$diagonal), dimnames = list(cells, cells))
    counts <- Matrix::sparseMatrix(i = rep.int(1L, length(idx)), j = idx, x = 1,
                                   dimnames = list("placeholder", cells))
    object <- SeuratObject::CreateSeuratObject(counts)
    object[["RNA_snn"]] <- SeuratObject::as.Graph(graph)
    obj <- EnumerateLouvain(object, graph = "RNA_snn", max_clusters = Inf)
    ans <- SeuratObject::Tool(obj, slot = "SUNLouvainPath")
    meta <- ans$settings$auto_weights
    stopifnot(meta$selection == "exact_match", meta$max_scaled_error == 0,
              meta$changed_edges == 0, identical(ans$partitions$cell, cells))
    check <- function(x, y) stopifnot(isTRUE(all.equal(x, y, tolerance = 0)))
    check(as.matrix(ans$partitions[, -1L, drop = FALSE]), expected$labels)
    check(ans$intervals, expected$intervals)
    check(ans$scores[names(expected$scores)], expected$scores)
    check(ans$recommendation[names(expected$recommendation)], expected$recommendation)
    cat(dataset, "cells =", length(cells), "k =", meta$k_used, "maximum error =", meta$max_scaled_error,
        "partitions =", nrow(ans$scores), "intervals =", nrow(ans$intervals), "\n")
}

ids <- c("a", "b", "c")
counts <- Matrix::sparseMatrix(i = c(1L, 1L, 1L), j = 1:3, x = 1, dimnames = list("feature", ids))
obj <- SeuratObject::CreateSeuratObject(counts)
graph <- Matrix::sparseMatrix(i = c(1, 2, 2, 3), j = c(2, 1, 3, 2), x = c(.36, .36, 1, 1),
                              dims = c(3L, 3L), dimnames = list(ids, ids))
obj[["RNA_snn"]] <- SeuratObject::as.Graph(graph)
obj <- EnumerateLouvain(obj, graph = "RNA_snn", k = 2L)
out <- SeuratObject::Tool(obj, slot = "SUNLouvainPath")
stopifnot(out$auto_graph[1, 2] == 1/3, out$auto_graph[2, 3] == 1,
          out$settings$auto_weights$changed_edges == 1, obj[["RNA_snn"]][1, 2] == .36,
          out$settings$auto_weights$max_scaled_error == abs(.36 - 1/3))
cat("decimal example: 0.36 -> 1/3; max error =", out$settings$auto_weights$max_scaled_error, "\n")
