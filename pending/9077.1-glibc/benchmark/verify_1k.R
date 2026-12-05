args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 5:6)
label <- args[1]
lib <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
package <- args[3]
version <- args[4]
out <- args[5]
stopifnot(!file.exists(out), dir.create(out, recursive = TRUE))
.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(SeuratObject))
ns <- loadNamespace(package, lib.loc = lib)
workers <- as.integer(Sys.getenv("MML_VALIDATION_WORKERS", "4"))
stopifnot(workers %in% c(1L,10L))
stopifnot(as.character(packageVersion(package, lib.loc = lib)) == version,
          normalizePath(getNamespaceInfo(ns, "path"), winslash = "/") == file.path(lib, package))
sha <- function(path) digest::digest(file = path, algo = "sha256")
hash_value <- function(x) digest::digest(serialize(x, NULL, version=2), serialize=FALSE, algo="sha256")
graph_path <- "/work/qa-inputs/graph.rds"
archive_path <- "/work/qa-inputs/beta5.rds"
expected_graph <- "00b085dce09e4b2a8f21092f574c3bfa6483a0ce85bd193f74584de669c777ec"
expected_archive <- "fa7eb90df470ac5936c6be8e955eccddcbe75aa9b83983e4ec6db6b4c4555a85"
dll_sha <- sha(getLoadedDLLs()[[package]][["path"]])
stopifnot(identical(dll_sha,Sys.getenv("MML_EXPECTED_DLL_SHA256")),startsWith(normalizePath(getLoadedDLLs()[[package]][["path"]],winslash="/"),paste0(lib,"/MML/")))
if (label %in% c("beta13","optimized")) {
  known <- c(beta13="232d386e16ac004ba09d6fd97f180589ba92e73c26090dcae115d0d4a37dde54",
             optimized="845e8bb5a14051357a9b074d0fbda86b5f9351a0014e93f378b7cbea6c459c1b")
  stopifnot(dll_sha == known[[label]])
}
stopifnot(sha(graph_path) == expected_graph, sha(archive_path) == expected_archive)
g <- readRDS(graph_path)
cells <- colnames(g)
n <- length(cells)
stopifnot(inherits(g,"Graph"), n == 1000L, identical(cells, rownames(g)), !anyDuplicated(cells),
          Matrix::isSymmetric(g, tol=0), Matrix::nnzero(Matrix::triu(g,k=1L)) == 45159L)
counts <- Matrix::sparseMatrix(i=rep.int(1L,n), j=seq_len(n), x=1, dims=c(1L,n),
                               dimnames=list("placeholder",cells))
obj <- CreateSeuratObject(counts=counts, project="NormalFibro")
obj[["RNA_snn"]] <- g
enumerate <- getExportedValue(package,"EnumerateLouvain")
invisible(gc())
elapsed <- system.time({
  clustered <- enumerate(obj, graph="RNA_snn", weights="jaccard",k=20L,louvain_engine="simple",
                         r_max=Inf,max_clusters=Inf,workers=workers)
})[["elapsed"]]
result <- if ("MMLResults" %in% getNamespaceExports(package)) getExportedValue(package,"MMLResults")(clustered) else
  SeuratObject::Tool(clustered, slot="SUNLouvainPath")
settings <- result$settings
stopifnot(identical(settings$vertex_order,cells), identical(result$partitions$cell,cells),
          settings$k_used == 20L, settings$workers == workers, settings$search_plan$effective_workers == workers,
          settings$r_max == "Inf", settings$max_clusters == Inf,
          settings$louvain_engine == "simple")
fields <- c("partitions","intervals","scores","recommendation")
actual <- result[fields]
old <- readRDS(archive_path)[fields]
check <- function(reference, name) {
  for (i in fields) {
    if (!identical(actual[[i]], reference[[i]]))
      stop(sprintf("%s / %s: %s", name,i,paste(all.equal(actual[[i]], reference[[i]], tolerance=0),collapse="; ")))
  }
}
check(old,"Beta 5 frozen result")
if (length(args)==6) check(readRDS(args[6]),"current independently rerun Beta 13")
axis <- actual$intervals
stopifnot(ncol(actual$partitions) == 2797L, nrow(axis) == 2882L, nrow(actual$scores) == 2796L,
          axis$lower[1] == "0", axis$lower_closed[1L], tail(axis$upper,1L) == "Inf",
          !tail(axis$upper_closed,1), !anyNA(actual$scores$modularity_exact))
if (label=="beta13") saveRDS(actual,file.path(out,"reference.rds"),version=2,compress="gzip")
checks <- vapply(actual,hash_value,"")
receipt <- list(label=label,package=package,version=version,input_fingerprint=expected_graph,
                historical_beta5_rds=expected_archive,dll_sha256=dll_sha,
                cells=n,edges=45159L,elapsed_sec=elapsed,workers=settings$search_plan$effective_workers,
                groups_min=min(actual$scores$n_clusters),groups_max=max(actual$scores$n_clusters),
                r_range=c("0","Inf"), distinct_partitions=nrow(actual$scores),interval_rows=nrow(axis),
                singleton_point_intervals=sum(axis$lower==axis$upper),fields_sha256=as.list(checks),
                output_sha256=hash_value(actual), recommended=actual$recommendation,
                optimum=actual$scores[actual$scores$is_max,,drop=FALSE])
jsonlite::write_json(receipt,file.path(out,"receipt.json"),pretty=TRUE,auto_unbox=TRUE,digits=NA)
cat("MATCH:",label,"/ frozen Beta 5",if(length(args)==6)"/ rerun Beta 13" else "",
    "\nAll four tables identical; combined SHA256:",receipt$output_sha256,"\n")
print(actual$scores[actual$scores$is_max,,drop=FALSE])
print(actual$recommendation)
