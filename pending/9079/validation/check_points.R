source("validation/graph.R")
Sys.setenv(PKG_CPPFLAGS=paste0('-I"', normalizePath(Sys.getenv("MML9078_SRC","../9078/MML/src"),winslash="/"),'"'))
Rcpp::sourceCpp("validation/probe.cpp",cacheDir="validation/probe-build")
points <- read.delim("validation/probe.tsv")$r
fixed <- fixed_points(n,edges$i,edges$j,match(edges$x,wt),wt,ov,as.character(points))
fit <- readRDS(file.path(Sys.getenv("MML_TRIALS"),"v9079_full","fit.rds"))
stopifnot(identical(rownames(g), fit$raw$partitions$cell))
rows <- fit$raw$intervals
write.table(rows[c("lower","upper","lower_closed","upper_closed","partition")],
     "validation/endpoint_lookup.tsv",row.names=FALSE,sep="\t",quote=FALSE)
ids <- system2(Sys.getenv("PYTHON","python"),c("-B","validation/lookup.py"),stdout=TRUE)
stopifnot(length(ids)==length(points))
for (i in seq_along(ids)) stopifnot(identical(fixed[,i],fit$raw$partitions[[ids[i]]]))
jsonlite::write_json(list(points=points,matched=length(points),raw_labels_per_point=n,
     old="9078 exact fixed-point optimizer, 10 starts, seed 0",candidate="9079 complete continuous output"),
    "validation/fixed-comparison.json",auto_unbox=TRUE,pretty=TRUE)
cat("Exact fixed queries",length(points),"passed\n")
