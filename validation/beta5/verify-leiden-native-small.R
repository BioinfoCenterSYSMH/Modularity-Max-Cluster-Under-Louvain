# Rscript --vanilla verify-leiden-native-small.R LIBRARY OUTPUT_TSV
# Test the raw optimizer on 18 seeded support graphs at five resolutions each.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
.libPaths(c(normalizePath(args[1L]), .libPaths()))
stopifnot(packageVersion("SUNLouvainPath") == "0.3.1.9005",
          packageVersion("leidenbase") == "0.1.36")
scan <- getFromNamespace("leiden_path_cpp", "SUNLouvainPath")
set.seed(1969)
result <- data.frame()
for (id in seq_len(18)) {
  n <- 8L
  g <- matrix(0L, n, n)
  g[upper.tri(g)] <- sample(c(0L, 0L, 0L, 1L, 1L), n*(n-1L)/2L, replace=TRUE)
  g <- g+t(g)
  diag(g) <- sample(0:1,n,replace=TRUE)
  edges <- which(upper.tri(g) & g>0,arr.ind=TRUE)
  graph <- igraph::graph_from_adjacency_matrix(g, mode="directed", weighted=TRUE)
  seed <- 11L + id
  num_iter <- if(id %% 2L) 1L else 3L
  sizes <- if (id %% 3L) rep(1L,n) else sample(1:4,n,replace=TRUE)
  mem <- if (id %% 4L) seq_len(n) else sample(1:4,n,replace=TRUE)
  if (id == 16L) mem <- c(1L, 4L, 4L, 7L, 7L, 7L, 1L, 1L)
  points <- c(0.291,0.567,0.827,1.23,3.14159)
  for (r in points) {
    path <- scan(n, edges[,1L], edges[,2L], diag(g)>0, character(), as.character(r),
                 1L, num_iter, seed, mem-1L, sizes)
    row <- tail(path$intervals,1L)
    exact <- path$membership[,row$partition]
    raw <- leidenbase::leiden_find_partition(graph, "RBConfigurationVertexPartition",
                 initial_membership=mem, node_sizes=sizes, seed=seed,
                 num_iter=num_iter, resolution_parameter=r)$membership
    same_raw <- identical(as.integer(raw),exact)
    same_membership <- identical(match(raw,unique(raw)), match(exact,unique(exact)))
    result <- rbind(result,data.frame(graph=id, seed, num_iter, r, same_raw,
                         same_membership, exact=paste(exact,collapse=""), native=paste(raw,collapse="")))
  }
}
print(result[!result$same_raw,])
print(table(result$same_raw, result$same_membership))
write.table(result, args[2L],sep="\t",row.names=FALSE,quote=FALSE)
stopifnot(nrow(result) == 90L, all(result$same_raw), all(result$same_membership))
