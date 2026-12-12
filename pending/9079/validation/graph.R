library(Matrix)
library(SeuratObject)
graph_path <- Sys.getenv("MML_FROZEN_GRAPH")
g <- readRDS(graph_path)$g
n <- nrow(g)
edges <- summary(drop0(triu(as(g, "dgCMatrix"),1)))
wt <- unique(edges$x)
ov <- round(40*wt/(1+wt))
stopifnot(n==406,all(ov/(40-ov)==wt))
obj <- CreateSeuratObject(Matrix(1,1,n,sparse=TRUE,dimnames=list("gene",rownames(g))))
obj[["RNA_snn"]] <- g
