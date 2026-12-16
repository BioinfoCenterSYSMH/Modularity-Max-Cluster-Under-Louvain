library(MML)

# Each positive edge is its own component. At 7/2 a pair splits into two
# singletons. Once those cells are assigned to recipients, the result fits
# the cap again. At 14 every cell is a singleton.
cells <- paste0("C",1:6)
g <- Matrix::sparseMatrix(i=c(1,3,5),j=c(2,4,6),x=c(1,2,4),
    dims=c(6,6),dimnames=list(cells,cells))
obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(1,1,6,sparse=TRUE,
    dimnames=list("gene",cells)))
obj[["RNA_snn"]] <- SeuratObject::as.Graph(g+Matrix::t(g))
compare <- function(retain, merge, limit, workers, algo) {
    MMLResults(suppressMessages(EnumerateLouvain(obj,"RNA_snn",weights="stored",
        louvain_engine="seurat",workers=workers,split_points=c("2","7","15"),
        max_clusters=2L,r_max=limit,seurat.control=list(keep.raw=retain,algorithm=algo,
        group.singletons=merge,n.start=3L,n.iter=3L,verbose=FALSE,
        resolution=c("0","7/2","7","14","15")))))
}
for (algo in 1:2) for (merge in c(FALSE,TRUE)) for(limit in c(0,3.5,7,14,Inf)) {
    full <- compare(TRUE,merge,limit,1L,algo)
    brief <- compare(FALSE,merge,limit,2L,algo)
    stopifnot(!is.null(full$raw),is.null(brief$raw),all(is.na(brief$queries$raw_partition)))
    full$queries$raw_partition[] <- NA_character_
    fields <- c("partitions","intervals","scores","recommendation","queries","query_idents")
    stopifnot(identical(full[fields],brief[fields]))
    if (merge && is.infinite(limit)) {
        stopifnot(identical(brief$queries$status,
            c("filtered_max_clusters","ok","ok","filtered_max_clusters","filtered_max_clusters")),
            identical(brief$settings$search_plan$certified_exclusions$lower,c("0","14")),
            identical(brief$settings$search_plan$certified_exclusions$upper,c("7/2","Inf")))
    }
}
