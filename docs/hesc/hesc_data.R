# Keep each score tied to the same cells, partition IDs and cluster labels.
# MML 0.3.1.9080 supplies the original two example files unchanged.
read_hesc <- function(dataset) {
    hashes <- c(
        graph = "f17652aca87e21e8b72ac477374661bd22285729d1e9dc426a83270f5e3a027a",
        expected = "b25b7388406354b47f0c11d6941eab1594078ff48f1cedc877f1fd1d286125e6"
    )
    file <- paste0("hesc_", dataset, ".rds")
    path <- system.file("extdata", file, package = "MML", mustWork = TRUE)
    if (!identical(digest::digest(file = path, algo = "sha256"), hashes[[dataset]])) {
        stop(file, " differs from the reference data. Use MML 0.3.1.9080 for this example.")
    }
    readRDS(path)
}
