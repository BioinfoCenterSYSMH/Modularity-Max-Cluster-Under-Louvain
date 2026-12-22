# This process receives only a graph interchange directory, never a reference path.
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1L]
out <- args[2L]
options(warn = 1)
suppressPackageStartupMessages({
    library(Matrix)
    library(SeuratObject)
    library(MML)
})
save_json <- function(x, name) jsonlite::write_json(x, file.path(out, name),
    digits = NA, pretty = TRUE, auto_unbox = TRUE, na = "string", null = "null")
version_of <- function(x) as.character(packageVersion(x))
dll <- normalizePath(getLoadedDLLs()[["MML"]][["path"]], winslash = "/")
dll_sha <- digest::digest(dll, algo = "sha256", file = TRUE)
stopifnot(version_of("MML") == "0.3.1.9080",
          identical(normalizePath(find.package("MML")), normalizePath(file.path(Sys.getenv("R_LIBS"), "MML"))))
if (mode == "probe") {
    packages <- c("MML","Matrix","SeuratObject","Seurat","Rcpp","digest","filelock",
                  "parallelly","withr","jsonlite")
    versions <- lapply(setNames(packages, packages), function(p)
        if (nzchar(system.file(package = p))) version_of(p) else NULL)
    writeLines(capture.output(sessionInfo()), file.path(out,"r_session_info.txt"))
    save_json(list(R = R.version.string, R_home = R.home(), packages = versions,
        library_paths = .libPaths(), installation = normalizePath(find.package("MML"), winslash = "/"),
        dll = dll, dll_sha256 = dll_sha, built = packageDescription("MML")$Built,
        signature = capture.output(args(MML::EnumerateLouvain))), "probe.json")
    cat(R.version.string, version_of("MML"), dll_sha, "\n")
    quit("no", 0L)
}
stopifnot(dll_sha == args[3L])
input <- args[4L]
ids <- readLines(file.path(input, "ids.txt"))
k <- as.integer(readLines(file.path(input, "k.txt")))
n <- length(ids)
stopifnot(!anyDuplicated(ids), n > k, k > 0L)
validate <- function(obj) {
    g <- obj[["RNA_snn"]]
    stopifnot(validObject(obj), validObject(g), identical(colnames(obj), ids),
              identical(rownames(g), ids), identical(colnames(g), ids),
              isTRUE(Matrix::isSymmetric(g, tol=0)), all(Matrix::diag(g) == 0))
    g
}
if (mode == "graph") {
    file <- file.path(input, "edges.bin")
    stopifnot(file.size(file) %% 12 == 0)
    triples <- matrix(readBin(file, "integer", n=file.size(file)/4, size=4, endian="little"), nrow=3)
    i <- triples[1,]+1L
    j <- triples[2,]+1L
    t <- triples[3,]
    stopifnot(all(i >= 1 & i < j & j <= n & t >= 1 & t <= k))
    graph <- sparseMatrix(i=c(i,j), j=c(j,i), x=rep(t/(2L*k-t),2L),
                          dims=c(n,n), dimnames=list(ids,ids))
    # A non-empty assay is required only as a container for ordered cell names.
    dummy <- sparseMatrix(i=rep(1L,n), j=seq_len(n), x=rep(1,n),
                          dims=c(1L,n), dimnames=list("placeholder",ids))
    obj <- CreateSeuratObject(counts=dummy)
    graph <- as.Graph(graph)
    DefaultAssay(graph) <- "RNA"
    obj[["RNA_snn"]] <- graph
    g <- validate(obj)
    writeLines(colnames(g), file.path(out,"ids.txt"))
    writeBin(g@i, file.path(out,"i.bin"), size=4, endian="little")
    writeBin(g@p, file.path(out,"p.bin"), size=4, endian="little")
    writeBin(g@x, file.path(out,"x.bin"), size=8, endian="little")
    saveRDS(obj, file.path(out,"object.rds"), compress=FALSE)
    cat(n, "vertices,", length(g@x)/2, "edges\n")
    quit("no", 0L)
}
stopifnot(mode == "enumerate")
checked <- args[5L]
obj <- readRDS(file.path(checked,"object.rds"))
g <- validate(obj)
slot_matches <- function(x, name, type="integer", width=4) {
    path <- file.path(checked, name)
    file.size(path) == length(x)*width &&
        identical(x, readBin(path, type, n=length(x), size=width, endian="little"))
}
stopifnot(identical(ids, readLines(file.path(checked,"ids.txt"))),
          slot_matches(g@i, "i.bin"), slot_matches(g@p, "p.bin"),
          slot_matches(g@x, "x.bin", "double", 8))
limit <- switch(args[6L], halfline=Inf, window=6, stop("Unknown domain"))
workers <- as.integer(args[7L])
time <- system.time({
    fit <- MML::EnumerateLouvain(obj, graph="RNA_snn", k=k, weights="jaccard",
              split_points="auto", r_max=limit, workers=workers, max_clusters=Inf,
              louvain_engine="simple")
})
result <- MML::MMLResults(fit)
settings <- result$settings
part <- result$partitions
scores <- result$scores
iv <- result$intervals
saveRDS(result, file.path(out,"result.rds"), compress=FALSE)
stopifnot(identical(settings$vertex_order, ids), identical(part$cell, ids),
          settings$k_used == k, settings$weight_model == "jaccard",
          settings$louvain_engine == "simple", settings$max_clusters == Inf,
          as.character(settings$r_max) == as.character(limit), settings$diagonal == "ignored",
          identical(colnames(part)[-1], scores$partition),
          is.character(iv$lower), is.character(iv$upper),
          is.logical(iv$lower_closed), is.logical(iv$upper_closed), !anyNA(iv))
fields <- c("partition","n_clusters")
if ("modularity_exact" %in% names(scores)) {
    stopifnot(is.character(scores$modularity_exact))
    fields <- c(fields,"modularity_exact")
}
cand <- scores[fields]
cand$matrix_row <- seq_len(nrow(cand))-1L
emit <- function(table, name) write.table(table, file.path(out,name), row.names=FALSE, sep=",", quote=FALSE)
emit(cand, "candidates.csv")
iv <- iv[c("lower","upper","lower_closed","upper_closed","partition","n_clusters")]
for (field in c("lower_closed","upper_closed")) iv[[field]] <- ifelse(iv[[field]], "True", "False")
emit(iv, "intervals.csv")
con <- file(file.path(out,"members.bin"), "wb")
for (p in scores$partition) {
    z <- part[[p]]
    stopifnot(is.integer(z), !anyNA(z), length(z)==n)
    writeBin(z, con, size=4L, endian="little")
}
close(con)
settings$vertex_order <- NULL
settings$max_clusters <- "Inf"
save_json(list(settings=settings, dll_sha256=dll_sha, partitions=nrow(cand), intervals=nrow(iv),
               elapsed_s=unname(time["elapsed"]), user_s=unname(time["user.self"]),
               system_s=unname(time["sys.self"])), "enumeration.json")
cat(nrow(cand), "partitions,", nrow(iv), "intervals,", time["elapsed"], "s\n")
