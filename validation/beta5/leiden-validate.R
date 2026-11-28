# Usage: Rscript --vanilla leiden-validate.R R_LIBRARY UPSTREAM_SRC OUTPUT_DIR
# Optional PYTHON and RCPP_CACHE_DIR environment variables select a Python 3
# executable and a persistent Rcpp compilation cache.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
.libPaths(c(normalizePath(args[1L]), .libPaths()))
src <- normalizePath(args[2L], winslash = "/")
dest <- normalizePath(args[3L], winslash = "/")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
stopifnot(requireNamespace("leidenbase", quietly=TRUE), packageVersion("leidenbase") == "0.1.36",
          packageVersion("Seurat") == "5.5.0", packageVersion("SUNLouvainPath") == "0.3.1.9005")
include <- file.path(src, c("include","leidenalg"))
incflags <- paste(sprintf('-I"%s"', c(include, src, system.file("include", package="BH"))), collapse=" ")
dll <- getLoadedDLLs()[["leidenbase"]][["path"]]
Sys.setenv(PKG_CPPFLAGS=incflags, PKG_LIBS=paste0('"',dll,'"'))
Rcpp::sourceCpp(file.path(here, "leiden-upstream-oracle.cpp"),
                cacheDir=Sys.getenv("RCPP_CACHE_DIR", unset=tempdir()))
py <- Sys.getenv("PYTHON", unset="python")
run_leiden <- getFromNamespace("RunLeiden", "Seurat")
canonical <- function(x) match(x, unique(x))
pair <- rbind(c(1,2))
square <- rbind(c(1,2),c(2,3),c(3,4),c(1,4))
diamond <- rbind(square,c(1,3),c(3,5))
kite <- rbind(diamond,c(5,6),c(5,7),c(6,7),c(2,7))
graph_case <- function(n, edges, loops=integer(),seed=1L,passes=2L,
                       initial=seq_len(n), sizes=rep(1L,n), weighted=FALSE) {
    w <- matrix(0,n,n)
    for (j in seq_len(nrow(edges))) {
        from <- edges[j,1]; to <- edges[j,2]
        w[from,to] <- w[to,from] <- if (weighted) 1/(1+j) else 1
    }
    diag(w)[loops] <- 1
    colnames(w) <- rownames(w) <- paste0("c", seq_len(n))
    list(w=w, seed=as.integer(seed),passes=as.integer(passes),
         initial=as.integer(initial),sizes=as.integer(sizes))
}
cases <- list(pair=graph_case(2,pair), loops=graph_case(2,pair,1:2), unary=graph_case(1,pair[0,,drop=FALSE],1),
    diagonal_only=graph_case(3,pair[0,,drop=FALSE],1:3),
    square=graph_case(4,square), square_seed9=graph_case(4,square,seed=9),
    square_weighted=graph_case(4,square,weighted=TRUE), mixed_loops=graph_case(4,square,c(1,3)),
    nontrivial_start=graph_case(5,diamond,1:5,4,3,c(1,1,1,2,2),c(1,3,1,2,1)),
    disconnected=graph_case(5,rbind(c(1,2),c(2,3),c(4,5)),1:3),
    isolated=graph_case(5,rbind(c(1,2),c(2,3),c(1,3)),4),
    multilevel=graph_case(7,kite,c(2,5),seed=7), multilevel_onepass=graph_case(7,kite,c(2,5),seed=7,passes=1),
    multi_start=graph_case(7,kite,c(2,5),seed=3,passes=3,initial=c(3,3,2,2,1,1,1)))
# Deterministic larger fixtures exercise the upstream queue, renumbering,
# contraction, seeded visits and unequal node sizes under varied topology.
set.seed(91640)
for (j in 1:12) {
    n <- 6L + (j %% 5L)
    pairs <- t(combn(n,2))
    edges <- pairs[runif(nrow(pairs)) < c(.25,.45,.65)[1+j%%3L],,drop=FALSE]
    loops <- which(runif(n)<.3)
    initial <- if (j%%2L == 0L) seq_len(n) else sample.int(4L,n,replace=TRUE)
    cases[[sprintf("synthetic_%02d",j)]] <- graph_case(n,edges,loops,seed=23L*j,
        passes=1L+j%%3L,initial=initial,sizes=sample.int(4L,n,replace=TRUE),weighted=TRUE)
}
summary <- diffs <- list()
for (case in names(cases)) {
    cfg <- cases[[case]]
    w <- cfg$w
    n <- nrow(w)
    mat <- as(Matrix::Matrix(w, sparse=TRUE), "generalMatrix")
    g <- SeuratObject::as.Graph(mat)
    object <- SeuratObject::CreateSeuratObject(Matrix::sparseMatrix(
        i = rep(1L,n), j = seq_len(n), x = 1, dims = c(1L,n),
        dimnames = list("gene", colnames(w))))
    object[["RNA_snn"]] <- g
    # Use the native R graph adapter (default direction, diagonal convention).
    ig <- igraph::graph_from_adjacency_matrix(mat, weighted=TRUE)
    arcs <- igraph::as_edgelist(ig, names=FALSE)
    storage.mode(arcs) <- "integer"
    inputs <- tempfile(); queries <- tempfile()
    write.table(arcs,inputs,row.names=FALSE,col.names=FALSE,sep="\t")
    status <- system2(py,c(shQuote(file.path(here,"leiden-probes.py")),n,shQuote(inputs),shQuote(queries)))
    stopifnot(status == 0)
    points <- read.delim(queries, colClasses="character")
    query <- paste0(points$p,"/",points$q)
    ref <- upstream_exact(n,arcs,points$p,points$q,cfg$seed,cfg$passes,cfg$initial,cfg$sizes)
    res <- suppressMessages(SUNLouvainPath::EnumerateLouvain(object, graph="RNA_snn",
        weights="stored",workers=1L,max_clusters=Inf,louvain_engine="seurat",
        seurat.control=list(algorithm=4L, resolution=query, random.seed=cfg$seed, n.iter=cfg$passes,
                            initial.membership=cfg$initial,node.sizes=cfg$sizes,verbose=FALSE)))
    out <- SeuratObject::Tool(res, slot="SUNLouvainPath")
    stopifnot(all(out$queries$status == "ok"))
    raw <- as.matrix(out$raw$partitions[,out$queries$raw_partition,drop=FALSE])
    eq_raw <- vapply(seq_along(query),function(i) identical(as.integer(raw[,i]),ref[,i]),logical(1))
    eq_part <- vapply(seq_along(query),function(i) identical(canonical(raw[,i]),canonical(ref[,i])),logical(1))
    compared <- which(points$native == "1")
    native <- vapply(compared,function(i) tryCatch(as.integer(run_leiden(g, partition.type="RBConfigurationVertexPartition", resolution.parameter=
            as.numeric(points$double[i]), random.seed=cfg$seed,n.iter=cfg$passes,
            initial.membership=cfg$initial, node.sizes=cfg$sizes)), error=function(e) {
                if (case != "unary") stop(e)
                rep(NA_integer_,n)
            }), integer(n))
    dim(native) <- c(n,length(compared))
    ok <- colSums(is.na(native)) == 0
    native_errors <- sum(!ok)
    native <- native[,ok,drop=FALSE]
    compared <- compared[ok]
    native_raw <- vapply(seq_along(compared),function(j) identical(native[,j],ref[,compared[j]]),logical(1))
    native_part <- vapply(seq_along(compared),function(j)
        identical(canonical(native[,j]),canonical(ref[,compared[j]])),logical(1))
    summary[[case]] <- data.frame(case=case,cells=n,all_breakpoints=n<=5,
        exact_probes=length(query),exact_rank_labels=sum(eq_raw),exact_memberships=sum(eq_part),
        native_probes=length(compared),native_rank_labels=sum(native_raw),native_memberships=sum(native_part),
        native_errors=native_errors)
    encode <- function(x) paste(x,collapse=",")
    for (i in which(!eq_raw))
        diffs[[length(diffs)+1L]] <- data.frame(case=case,probe=query[i],source="MML",
            reference=encode(ref[,i]),observed=encode(raw[,i]),membership_difference=!eq_part[i],
            native_resolution=NA_character_,reference_at_native_resolution=NA_character_,
            different_at_same_binary_resolution=NA)
    for (j in which(!native_raw)) {
        i <- compared[j]
        binary_ref <- upstream_exact(n,arcs,points$double_p[i],points$double_q[i],cfg$seed,
                                     cfg$passes,cfg$initial,cfg$sizes)[,1L]
        diffs[[length(diffs)+1L]] <- data.frame(case=case,probe=query[i],source="native",
            reference=encode(ref[,i]),observed=encode(native[,j]),membership_difference=!native_part[j],
            native_resolution=paste(points$double_p[i],points$double_q[i],sep="/"),
            reference_at_native_resolution=encode(binary_ref),
            different_at_same_binary_resolution=!identical(canonical(native[,j]),canonical(binary_ref)))
    }
    print(summary[[case]],row.names=FALSE)
}
results <- do.call(rbind,summary)
details <- if (length(diffs)) do.call(rbind,diffs) else
    data.frame(case=character(),probe=character(),source=character(),reference=character(),
               observed=character(),membership_difference=logical(),native_resolution=character(),
               reference_at_native_resolution=character(),different_at_same_binary_resolution=logical())
write.table(results,file.path(dest,"leiden-validation.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(details,file.path(dest,"leiden-differences.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
stopifnot(all(results$exact_probes == results$exact_rank_labels))
