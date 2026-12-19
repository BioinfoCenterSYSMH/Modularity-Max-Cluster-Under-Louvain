# Each tile uses the same native starts, seed and exact boundary rules.
# Raw (including original label permutations) and grouped IDs are interned
# independently. Locate each query once, including queries past the domain.
mml_seurat_disk <- function(g,vertices,cells,ranges,control,settings,scan) {
    n <- g$n
    total <- window_info_cpp(g,character(),"0",ranges$r_max,TRUE,TRUE)$total
    d <- mml_outdir(settings$output_dir)
    f <- file.path(d,"membership.bin")
    writer <- disk_open_cpp(n,total,f)
    complete <- FALSE
    on.exit(mml_close_writer(writer,f,complete))
    if(control$keep.raw) {
        rf <- file.path(d,"raw.bin")
        raw_writer <- disk_open_cpp(n,"0",rf)
        on.exit(mml_close_writer(raw_writer,rf,complete),add=TRUE)
    }
    nq <- length(control$resolution)
    qtable <- data.frame(resolution=character(nq),status=character(nq),
                         raw_partition=rep.int(NA_integer_,nq),partition=rep.int(NA_integer_,nq))
    idents <- matrix(NA_integer_,n,nq)
    add <- function(ptr,block,t) {
        num <- if(t=="0") rep.int("0",ncol(block$membership)) else
                cp_score_numerators_cpp(block$scores$modularity_exact,t)
        disk_add_cpp(ptr,list(membership=lapply(seq_len(ncol(block$membership)),
                     function(j) block$membership[,j]),numerators=num,intervals=block$intervals))
    }
    parts <- ranges$split_points
    if(!length(parts) && ranges$r_max!="0") parts <- tile_mid_cpp("0",ranges$r_max)
    if(ranges$r_max=="Inf") parts <- resolution_ranges_cpp(c(parts,"4","16"),"Inf")$split_points
    one <- function(l,h,closed,p) {
        ix <- window_info_cpp(g,control$resolution,l,h,closed||h=="Inf",FALSE)$ids
        inner <- character()
        if(p$workers>1L && l!=h){
            inner <- tile_mid_cpp(l,h)
            while(length(inner)+1L<min(p$workers,64L)){
                inner <- c(inner,unname(mapply(tile_mid_cpp,c(l,inner),c(inner,h))))
                inner <- resolution_ranges_cpp(inner,h)$split_points
            }
        }
        block <- scan(l,h,closed,p,control$resolution[ix],inner)
        ids <- add(writer,block,total)
        if(control$keep.raw) {
            raw_ids <- add(raw_writer,block$raw,"0")
            block$queries$raw_partition <- raw_ids[block$queries$raw_partition]
        }
        if(length(ix)){
            block$queries$partition <- ids[block$queries$partition]
            qtable[ix,] <<- block$queries
            idents[,ix] <<- block$query_idents
        }
        list(count=length(ids),used=block$search_plan$effective_workers)
    }
    info <- mml_tiles(c("0",parts),c(parts,ranges$r_max),ranges$r_max!="Inf",settings$replan,one)
    path <- disk_finish_cpp(writer)
    ids <- if(length(path$checksums)) paste0("P",seq_along(path$checksums)) else character()
    path$membership <- mml_disk_ref(f,vertices,cells,ids,path$checksums)
    path$disk_dir <- d
    if(control$keep.raw) {
        raw <- disk_finish_cpp(raw_writer)
        raw_ids <- paste0("Raw",seq_along(raw$checksums))
        raw$intervals$n_clusters <- raw$cluster_counts[raw$intervals$partition]
        raw$intervals$partition <- raw_ids[raw$intervals$partition]
        path$raw <- list(partitions=mml_disk_ref(rf,vertices,cells,raw_ids,raw$checksums),
                         intervals=raw$intervals)
    }
    if(any(!nzchar(qtable$status))) stop("Incomplete MML query coverage.")
    path$queries <- qtable
    path$query_idents <- idents
    path$search_plan <- list(mode="windowed_exact",effective_workers=info$workers,
        scan_split_points=info$tiles$lower[-1L],scan_r_max=ranges$r_max,
        scan_upper_closed=ranges$r_max!="Inf",allocation=info)
    complete <- TRUE
    path
}
