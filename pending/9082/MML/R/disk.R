# Column-major little-endian int32 files. A reference keeps the original graph
# axis separate from the Seurat axis to represent absent vertices as NA.
mml_disk_validate <- function(x) {
    bytes <- 4 * length(x$vertices) * length(x$ids)
    size <- file.size(x$file)
    if (length(size) != 1L || is.na(size) || size != bytes || dir.exists(x$file))
        stop("Missing or incorrectly sized MML partition file: ", x$file, call. = FALSE)
    if (is.null(x$checksums)) {
        # Compatibility with manually constructed local references. Normal
        # MML output has per-column checksums and does not read the full file.
        if (is.null(x$file_hash) ||
            !identical(x$file_hash, digest::digest(file = x$file, algo = "sha256", serialize = FALSE)))
            stop("MML partition file checksum mismatch.", call. = FALSE)
    } else if (length(x$checksums) != length(x$ids)) {
        stop("Invalid MML partition index.", call. = FALSE)
    }
    invisible(TRUE)
}

mml_disk_ref <- function(file, vertices, cells, ids, checksums = NULL) {
    if (!length(ids)) ids <- character()
    valid <- function(v) is.character(v) && !anyNA(v) && !anyDuplicated(v)
    if (!valid(vertices) || !length(vertices) || !valid(cells) ||
        !all(vertices %in% cells) || !valid(ids) || "cell" %in% ids ||
        (!is.null(checksums) && (!is.character(checksums) || anyNA(checksums))))
        stop("Invalid MML disk axes or checksum metadata.", call. = FALSE)
    file <- normalizePath(file, winslash = "/", mustWork = TRUE)
    hash <- if (is.null(checksums)) digest::digest(file = file, algo = "sha256", serialize = FALSE)
    x <- structure(list(file = file, vertices = unname(vertices), cells = unname(cells),
                        ids = unname(ids), checksums = unname(checksums), file_hash = hash),
                   class = "MMLDiskPartitions")
    mml_disk_validate(x)
    x
}

dim.MMLDiskPartitions <- function(x) c(length(x$cells), 1L + length(x$ids))

dimnames.MMLDiskPartitions <- function(x) list(x$cells, c("cell", x$ids))

print.MMLDiskPartitions <- function(x, ...) {
    cat("MML disk partitions:", length(x$cells), "cells,", length(x$ids), "partitions\n",
        "File: ", x$file, "\n", sep = " ")
    invisible(x)
}

mml_disk_index <- function(i, axis, what) {
    if (is.null(i)) return(integer())
    if (is.object(i) || !is.null(dim(i)) || anyNA(i))
        stop("Invalid ", what, " index.", call. = FALSE)
    if (is.character(i)) {
        k <- match(i, axis)
    } else if (is.logical(i)) {
        if (!(length(i) %in% c(0L, 1L, length(axis))))
            stop("Logical ", what, " index must be scalar or match the axis.", call. = FALSE)
        k <- seq_along(axis)[i]
    } else if (is.numeric(i) && all(is.finite(i)) && all(i == trunc(i))) {
        k <- seq_along(axis)[unname(i)]
    } else {
        stop("Use names, whole numbers or a logical index for ", what, ".", call. = FALSE)
    }
    if (anyNA(k)) stop("Unknown or out-of-range ", what, ".", call. = FALSE)
    unname(k)
}

mml_check_read <- function(x, columns, rows, limit=Inf) {
    ncols <- sum(columns>1L)
    if(!ncols) return(invisible(NULL))
    need <- (4*length(x$vertices)+ncols*(4*length(rows)+128)+32*length(rows))/1048576
    if(need<8 && is.infinite(limit)) return(invisible(NULL))
    sys <- mml_resources(refresh=TRUE)
    if(!sys$rss_known && is.finite(limit)) stop("A process memory limit requires a working RSS probe.")
    available <- min(limit-sys$rss_mb,sys$available_mb,sys$vector_free_mb)
    if(need>0.8*available)
        stop(sprintf("MML read preflight: %.2f MiB estimated for this request. Select fewer partitions or cells.",need),
             call.=FALSE)
    invisible(NULL)
}
mml_disk_table <- function(x, columns, rows, limit=Inf) {
    mml_disk_validate(x)
    mml_check_read(x,columns,rows,limit)
    selected <- x$cells[rows]
    map <- if (identical(x$vertices, x$cells)) rows else match(selected, x$vertices)
    if (is.null(x$checksums) && any(columns > 1L)) {
        con <- file(x$file, "rb")
        on.exit(close(con))
    }
    take <- function(j) {
        if (j == 1L) return(selected)
        k <- j - 1L
        n <- length(x$vertices)
        if (is.null(x$checksums)) {
            seek(con, where = 4 * n * (k - 1), origin = "start")
            v <- readBin(con, "integer", n = n, size = 4L, endian = "little")
            if (length(v) != n || anyNA(v) || any(v < 1L | v > n))
                stop("Invalid MML partition column.", call. = FALSE)
        } else {
            v <- disk_read_cpp(enc2utf8(x$file), n, k, x$checksums[[k]])
        }
        if (length(rows) == n && identical(map, seq_len(n))) v else v[map]
    }
    data <- lapply(columns, take)
    names(data) <- make.unique(c("cell", x$ids)[columns])
    structure(data, class = "data.frame", row.names = make.unique(selected))
}

# Like data.frame, a single subscript selects columns. Never materialize
# unrelated columns just to subset a few cells in one requested partition.
`[.MMLDiskPartitions` <- function(x, i, j, drop) {
    single <- nargs() - as.integer(!missing(drop)) < 3L
    caxis <- c("cell", x$ids)
    if (single) {
        cols <- if (missing(i)) seq_along(caxis) else mml_disk_index(i, caxis, "column")
        rows <- seq_along(x$cells)
    } else {
        cols <- if (missing(j)) seq_along(caxis) else mml_disk_index(j, caxis, "column")
        rows <- if (missing(i)) seq_along(x$cells) else mml_disk_index(i, x$cells, "cell")
    }
    tab <- mml_disk_table(x, cols, rows)
    if (single) return(tab)
    if (missing(drop)) drop <- length(cols) == 1L
    if (isTRUE(drop)) tab[, , drop = TRUE] else tab
}

MMLReadPartitions <- function(x, partitions = NULL, cells = NULL, ..., raw = FALSE,
                              memory_limit_mb = Inf) {
    memory_limit_mb <- mml_limit(memory_limit_mb,"memory_limit_mb")
    if (...length()) stop("Unknown argument to MMLReadPartitions.", call. = FALSE)
    if (!is.logical(raw) || length(raw) != 1L || is.na(raw))
        stop("raw must be TRUE or FALSE.", call. = FALSE)
    if (inherits(x, "Seurat")) x <- MMLResults(x)
    if (raw) {
        if (!is.list(x) || is.null(x[["raw"]]))
            stop("No raw optimizer partitions were retained.", call. = FALSE)
        x <- x[["raw"]]
    }
    if (!inherits(x, "MMLDiskPartitions") && !is.data.frame(x) && is.list(x))
        x <- if(inherits(x[["membership"]],"MMLDiskPartitions")) x[["membership"]] else x[["partitions"]]
    if (!(inherits(x, "MMLDiskPartitions") || is.data.frame(x)) ||
        !identical(colnames(x)[1L], "cell"))
        stop("Expected a Seurat object, MML result or MML partition table.", call. = FALSE)
    if (is.data.frame(x) && is.null(partitions) && is.null(cells)) return(x)
    ids <- colnames(x)[-1L]
    row_ids <- rownames(x)
    cols <- if (is.null(partitions)) seq_along(ids) else mml_disk_index(partitions, ids, "partition")
    rows <- if (is.null(cells)) seq_along(row_ids) else mml_disk_index(cells, row_ids, "cell")
    selection <- c(1L,cols+1L)
    if(inherits(x,"MMLDiskPartitions"))
        return(mml_disk_table(x,selection,rows,memory_limit_mb))
    x[rows, selection, drop = FALSE]
}
