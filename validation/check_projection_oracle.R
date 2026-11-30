# Rscript --vanilla check_projection_oracle.R <installed-library> <fixtures.json>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
lib <- normalizePath(args[[1L]])
.libPaths(c(lib, .libPaths()))
library(SUNLouvainPath, lib.loc = lib)
rows <- jsonlite::read_json(args[[2L]], simplifyVector = FALSE)
version <- as.character(packageVersion("SUNLouvainPath", lib.loc = lib))
stopifnot(version == "0.3.1.9010")
for (row in rows) {
    raw <- as.numeric(unlist(row$raw_hex))
    n <- ceiling((1 + sqrt(1 + 8 * length(raw))) / 2)
    pairs <- which(upper.tri(matrix(0, n, n)), arr.ind=TRUE)[seq_along(raw), , drop=FALSE]
    u <- pairs[,1L]
    v <- pairs[,2L]
    cells <- paste0("c", seq_len(n))
    graph <- Matrix::sparseMatrix(i=c(u,v), j=c(v,u), x=c(raw, raw),
        dims=c(n,n), dimnames=list(cells,cells))
    counts <- Matrix::sparseMatrix(i=rep(1L,n), j=seq_len(n), x=1,
        dims=c(1L,n), dimnames=list("feature",cells))
    obj <- SeuratObject::CreateSeuratObject(counts)
    obj[["RNA_snn"]] <- SeuratObject::as.Graph(graph)
    result <- suppressMessages(EnumerateLouvain(obj, k=row$supplied, workers=1L, r_max=0))
    out <- SeuratObject::Tool(result, slot="SUNLouvainPath")
    expected <- as.integer(unlist(row$codes))
    observed <- as.numeric(out$auto_graph[cbind(u,v)])
    meta <- out$settings$auto_weights
    if (meta$k_used != row$k || meta$selection != row$selection ||
        !identical(observed, expected / (2 * row$k - expected))) {
        stop("Oracle mismatch for ",row$name,"; k=",meta$k_used," vs ", row$k,
             "; selection=",meta$selection, " vs ",row$selection,
             "; projected=",paste(observed,collapse=","))
    }
    cat(row$name, row$k, row$selection, paste(expected, collapse=","), "\n")
}
cat(sprintf("PASS %d independent Fraction oracle cases via EnumerateLouvain, version %s.\n",
            length(rows), version))
