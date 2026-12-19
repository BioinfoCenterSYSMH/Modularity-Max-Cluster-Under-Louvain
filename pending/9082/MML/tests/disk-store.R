library(MML)
stopifnot(utils::packageVersion("MML") >= "0.3.1.9081")
local({
    api <- asNamespace("MML")
    bad <- function(x) stopifnot(inherits(try(force(x), silent = TRUE), "try-error"))
    file <- tempfile(pattern = "mml members ")
    open <- function() api$disk_open_cpp(3L, "10", enc2utf8(file))
    x <- c(1L, 1L, 2L)
    y <- c(1L, 2L, 3L)
    z <- c(2L, 1L, 1L)
    seg <- function(p, a, b, l, r)
        data.frame(partition = as.integer(p), lower = a, upper = b,
                   lower_closed = l, upper_closed = r, stringsAsFactors = FALSE)
    blocks <- list(
        list(membership = list(x, y), numerators = c("-10", "20"),
             intervals = seg(c(1, 2, 1), c("0", "1/3", "1/3"),
                             c("1/3", "1/3", "1/2"), c(TRUE, TRUE, FALSE),
                             c(FALSE, TRUE, FALSE))),
        list(membership = list(x, z, y), numerators = c("-10", "0", "20"),
             intervals = seg(c(1, 1, 2, 3), c("1/2", "2/3", "4/5", "1"),
                             c("2/3", "3/4", "1", "Inf"),
                             c(TRUE, FALSE, TRUE, TRUE), rep(FALSE, 4))))
    writer <- open()
    base <- api$cp_merge_open_cpp(3L, "10")
    for (j in seq_along(blocks)) {
        map <- api$disk_add_cpp(writer, blocks[[j]])
        stopifnot(identical(map, if (j == 1L) 1:2 else c(1L, 3L, 2L)))
        api$cp_merge_add_cpp(base, blocks[[j]])
    }
    got <- api$disk_finish_cpp(writer)
    expect <- api$cp_merge_finish_cpp(base)
    for (nm in c("scores", "cluster_counts", "recommendation", "intervals"))
        stopifnot(identical(got[[nm]], expect[[nm]]))
    # The touching edges at 1/2 merge. The omitted point at 2/3 stays omitted.
    stopifnot(nrow(got$intervals) == 6L, got$recommendation$recommended_resolution == "1/3",
              !got$intervals$upper_closed[3L], !got$intervals$lower_closed[4L],
              got$intervals$upper[3L] == "2/3", got$intervals$lower[4L] == "2/3")
    bad(api$disk_finish_cpp(writer))
    bad(open())
    axis <- c("a", "b", "c")
    cells <- c("c", "out", "a", "b")
    view <- api$mml_disk_ref(file, axis, cells, paste0("P", 1:3), got$checksums)
    idx <- match(cells, axis)
    ref <- data.frame(cell = cells, P1 = x[idx], P2 = y[idx], P3 = z[idx], row.names = cells)
    stopifnot(identical(dimnames(view), dimnames(ref)),
              identical(MMLReadPartitions(view), ref),
              identical(MMLReadPartitions(list(raw = list(partitions = view)), raw = TRUE), ref),
              identical(MMLReadPartitions(view, c("P3", "P1"), c("out", "b")),
                        ref[c("out", "b"), c("cell", "P3", "P1")]),
              identical(view[, "P3"], ref[, "P3"]),
              identical(view[1:2, c(1L, 3L)], ref[1:2, c(1L, 3L)]))
    bad(MMLReadPartitions(view, "P4"))
    bad(MMLReadPartitions(view, cells = "unknown"))
    # Flip a label without changing file size. An unrequested column is not read.
    writeBin(c(2L, 1L, 2L, y, z), file, size = 4L, endian = "little")
    stopifnot(identical(view[, "P2"], ref[, "P2"]))
    bad(view[, "P1"])
    writeBin(x, file, size = 4L, endian = "little")
    bad(view[, "P2"])
    empty <- tempfile()
    ans <- api$disk_finish_cpp(api$disk_open_cpp(3L, "0", enc2utf8(empty)))
    view <- api$mml_disk_ref(empty, axis, cells, character(), ans$checksums)
    stopifnot(identical(MMLReadPartitions(view), ref["cell"]),
              ans$recommendation$status == "no_eligible_partition")
})
