# The only commit operation is renaming a complete directory on the same volume.
cp_hash <- function(x) digest::digest(x,algo="sha256",serializeVersion=2L)
cp_file <- function(p) digest::digest(file=p,algo="sha256",serialize=FALSE)
cp_id <- function(i) sprintf("tile-%06d",i)
cp_new <- function(parent,prefix) {
    p <- tempfile(prefix,tmpdir=parent)
    if (!dir.create(p,showWarnings=FALSE)) stop("Cannot create work directory: ",p)
    p
}
cp_publish <- function(from,to) {
    if (file.exists(to) || !file.rename(from,to)) stop("Could not publish ",to)
}
cp_save <- function(x,d) {
    p <- file.path(d,"data.rds"); saveRDS(x,p,version=2L,compress=FALSE)
    writeLines(cp_file(p),file.path(d,"sha256"),useBytes=TRUE)
}
cp_read <- function(d) {
    p <- file.path(d,"data.rds"); h <- readLines(file.path(d,"sha256"),warn=FALSE)
    if (!identical(cp_file(p),h)) stop("Checkpoint checksum mismatch: ",d)
    readRDS(p)
}
cp_int <- function(x,n,lo=1,hi=.Machine$integer.max) {
    if (!is.numeric(x)||length(x)!=1L||is.na(x)||x!=floor(x)||x<lo||x>hi) stop("Invalid ",n)
    as.integer(x)
}
cp_config <- function(graph,cells,lo,hi,splits,parts,cap) {
    n <- cp_int(graph$n,"n")
    if(is.null(cells) && !is.null(graph$cells)) cells <- graph$cells
    if(is.null(graph[["type",exact=TRUE]])) graph[["type"]] <- graph[["types",exact=TRUE]]
    g <- graph[c("n","i","j","type","values","overlap","k")]
    if(any(vapply(g,is.null,logical(1)))) stop("The triangle needs n/i/j/type (or types)/values/overlap/k.")
    if(is.null(cells)) cells <- as.character(seq_len(n))
    if(!is.character(cells)||length(cells)!=n||anyNA(cells)||anyDuplicated(cells)) stop("Invalid cell axis.")
    if (length(cap)!=1L||!is.numeric(cap)||is.na(cap)||cap<1||floor(cap)!=cap) stop("Invalid max_clusters.")
    lo <- resolution_text(lo,"r_min"); hi <- resolution_text(hi,"r_max")
    if(length(lo)!=1L||length(hi)!=1L) stop("Expected scalar resolution bounds.")
    hi <- resolution_ranges_cpp(character(),hi)$r_max
    splits <- resolution_text(splits,"split_points")
    if(!identical(splits,"auto")) splits <- resolution_ranges_cpp(splits,hi)$split_points
    list(format="MML-Simple-9062-checkpoint-v1",graph=g,cells=unname(cells),
         lo=lo,hi=hi,splits=splits,parts=cp_int(parts,"parts",hi=65536L),
         cap=if(cap>=n) 0L else as.integer(cap))
}
cp_plan <- function(x) cp_open_cpp(x$graph,x$lo,x$hi,x$splits,x$parts,x$cap)
cp_header <- function(d) {
    h <- cp_read(file.path(d,"header"))
    if(!identical(h$format,"MML-Simple-9062-checkpoint-v1")) stop("Unknown checkpoint format.")
    h
}
cp_done <- function(d,h) dir.exists(file.path(d,cp_id(seq_along(h$lo))))
MMLCheckpointStatus <- function(checkpoint_dir) {
    d <- checkpoint_dir; h <- cp_header(d); done <- cp_done(d,h)
    jobs <- sort(list.files(d,pattern="^attempt-")); j <- if(length(jobs)) tail(jobs,1L) else NA_character_
    struct <- list(directory=normalizePath(d,winslash="/"),committed=sum(done),planned=length(done),
       attempt=j,intervals=data.frame(lower=h$lo,upper=h$hi,committed=done),
       last_workers=if(!is.na(j) && file.exists(file.path(d,j,"requested"))) as.integer(readLines(file.path(d,j,"requested"),warn=FALSE)) else NA_integer_)
    structure(struct,class="MMLCheckpointStatus")
}
MMLPause <- function(checkpoint_dir) {
    s <- MMLCheckpointStatus(checkpoint_dir)
    if (is.na(s$attempt)) return(invisible(FALSE))
    p <- file.path(checkpoint_dir,s$attempt)
    if(file.exists(file.path(p,"ended"))) return(invisible(FALSE))
    invisible(file.create(file.path(p,"STOP")))
}
cp_room <- function(ceiling) {
    if(is.function(ceiling)) ceiling <- mml_limit(ceiling(),"memory_limit_mb")
    r <- mml_resources()
    max(0,min(ceiling-r$rss_mb,r$available_mb,r$vector_free_mb))
}

cp_budget_plan <- function(x,plan) {
    withr::with_envvar(c(MML_OPTIONAL_MEMORY_MIB=format(plan$optional_cache_mb,
                        scientific=FALSE,trim=TRUE)),cp_plan(x))
}

cp_tile_bounded <- function(handle,h,i,plan) {
    w <- plan$workers
    repeat {
        b <- tryCatch(bounded_tile_cpp(handle,h$lo[i],h$hi[i],
                i==length(h$lo) && h$last_closed,w,plan$budget_mb,plan$ceiling_mb,NULL),
            error=function(e) {
                if(!grepl("MML_TILE_LIMIT:|MML_MEMORY_PRESSURE:",conditionMessage(e))) stop(e)
                e
            })
        if(!inherits(b,"error")) return(b)
        if(w<=1L) stop(conditionMessage(b), "\nCheckpoint interval ",i," of ",length(h$lo),
            " was not committed. Earlier tiles are safe. Resume with more room or use a new ",
            "directory and smaller intervals.",call.=FALSE)
        w <- max(1L,w%/%2L)
        message("Retrying checkpoint interval ",i," with ",w," worker(s).")
    }
}

cp_run <- function(d,workers,limit,x=NULL,memory_limit_mb=Inf,
                   storage=c("auto","memory","disk"),output_dir=NULL,tile_mb=Inf) {
    workers <- interval_worker_count(workers)
    storage <- match.arg(storage)
    if(!is.function(memory_limit_mb)) mml_limit(memory_limit_mb,"memory_limit_mb")
    mml_limit(tile_mb,"tile_mb")
    control <- function(g) mml_plan(g$n,length(g$i),workers,engine="simple",
        memory_limit_mb=memory_limit_mb,storage=storage,tile_mb=tile_mb)
    if(length(limit)!=1L||!is.numeric(limit)||is.na(limit)||limit<0||limit!=floor(limit)) stop("Invalid stop_after.")
    if(!dir.exists(d) && !dir.create(d,recursive=TRUE,showWarnings=FALSE) && !dir.exists(d)) stop("Cannot create checkpoint directory.")
    lock <- filelock::lock(file.path(d,"writer.lock"),timeout=0)
    if(is.null(lock)) stop("Another process owns the checkpoint writer lock.")
    on.exit(filelock::unlock(lock),add=TRUE)
    if(!dir.exists(file.path(d,"header"))) {
        if(is.null(x)) stop("Missing checkpoint header.")
        plan <- control(x$graph)
        pl <- cp_budget_plan(x,plan)
        init <- cp_new(d,".initial-"); dd <- file.path(init,"input"); dir.create(dd); cp_save(x,dd)
        h <- list(format=x$format,id=cp_hash(x),lo=pl$lo,hi=pl$hi,last_closed=pl$last_closed,total=pl$total)
        cp_save(h,init); cp_publish(init,file.path(d,"header"))
    } else {
        h <- cp_header(d)
        input <- file.path(d,"header","input")
        bytes <- file.size(file.path(input,"data.rds"))
        if(is.na(bytes)) stop("Missing checkpoint graph.")
        if(bytes/1048576 > .75*cp_room(memory_limit_mb))
            stop("Insufficient memory to reload the checkpoint graph. The saved tiles are unchanged.")
        y <- cp_read(input)
        if(!identical(cp_hash(y),h$id)||(!is.null(x)&&!identical(cp_hash(x),h$id))) stop("Checkpoint input, cell axis or settings differ.")
        x <- y
        plan <- control(x$graph)
        pl <- cp_budget_plan(x,plan)
        if(!identical(list(h$lo,h$hi,h$last_closed,h$total),list(pl$lo,pl$hi,pl$last_closed,pl$total))) stop("Checkpoint plan changed.")
    }
    done <- cp_done(d,h); jobs <- list.files(d,pattern="^attempt-[0-9]+$")
    a <- file.path(d,sprintf("attempt-%08d",length(jobs)+1L))
    if(!dir.create(a,showWarnings=FALSE)) stop("Cannot start checkpoint attempt.")
    writeLines(as.character(workers),file.path(a,"requested"))
    on.exit(file.create(file.path(a,"ended")),add=TRUE)
    count <- 0L
    for(i in which(!done)) {
        if(count>=limit || file.exists(file.path(a,"STOP"))) return(MMLCheckpointStatus(d))
        session <- control(x$graph)
        b <- cp_tile_bounded(pl$handle,h,i,session)
        tmp <- cp_new(a,paste0("working-",cp_id(i),"-"))
        cp_save(list(id=h$id,index=i,lo=h$lo[i],hi=h$hi[i],closed=i==length(done)&&h$last_closed,block=b),tmp)
        cp_publish(tmp,file.path(d,cp_id(i))); count <- count+1L
        rm(b)
    }
    # Release the native graph before reading back the last or largest tile.
    # The original v1 tiles remain immutable even if assembly is interrupted.
    pl$handle <- NULL
    invisible(gc(verbose=FALSE))
    sizes <- file.size(file.path(d,cp_id(seq_along(done)),"data.rds"))/1048576
    if(anyNA(sizes)) stop("Missing checkpoint tile.")
    room <- .75*cp_room(memory_limit_mb)
    largest <- max(c(0,sizes))
    if(largest>room)
        stop("One saved checkpoint tile exceeds available memory. Increase the budget and resume.")
    # RDS tiles are uncompressed. Reserve the largest tile in addition to
    # the full merge index, transfer columns, and R metadata.
    large <- 1.3*sum(sizes)+largest>room
    disk <- identical(storage,"disk") ||
            (identical(storage,"auto") && (identical(plan$storage,"disk") || large))
    if(!disk && large)
        stop("Insufficient memory for checkpoint assembly. Resume with storage = 'disk' or a larger budget.")
    if(disk) {
        dest <- mml_outdir(output_dir)
        datafile <- file.path(dest,"membership.bin")
        ag <- disk_open_cpp(x$graph$n,h$total,enc2utf8(datafile))
        on.exit(disk_abort_cpp(ag),add=TRUE)
    } else ag <- cp_merge_open_cpp(x$graph$n,h$total)
    used <- 0L
    worker_log <- integer(length(done))
    for(i in seq_along(done)) {
        if(sizes[i]>.75*cp_room(memory_limit_mb)) {
            invisible(gc(verbose=FALSE))
            if(sizes[i]>.75*cp_room(memory_limit_mb))
                stop("Memory pressure while merging checkpoint tiles. Saved intervals can be resumed.")
        }
        t <- cp_read(file.path(d,cp_id(i)))
        if(!identical(list(t$id,t$index,t$lo,t$hi,t$closed),list(h$id,i,h$lo[i],h$hi[i],i==length(done)&&h$last_closed))) stop("Checkpoint work item identity mismatch.")
        worker_log[i] <- length(t$block$scheduler$worker_busy_seconds)
        used <- max(used,worker_log[i])
        if(disk) disk_add_cpp(ag,t$block) else cp_merge_add_cpp(ag,t$block)
        rm(t)
    }
    if(length(done) && cp_room(memory_limit_mb)<=0)
        stop("Insufficient memory to finalize the result. The saved tiles can be resumed.")
    ret <- if(disk) disk_finish_cpp(ag) else cp_merge_finish_cpp(ag)
    ret$search_plan <- pl$metadata
    ret$search_plan$checkpoint_workers <- worker_log
    ret$search_plan$storage <- if(disk) "disk" else "memory"
    ret$search_plan$effective_workers <- used;ret$cell_axis <- x$cells
    ret$search_plan$checkpoint_dir <- normalizePath(d,winslash="/")
    if(disk) {
        ids <- if(length(ret$cluster_counts)) paste0("P",seq_along(ret$cluster_counts)) else character()
        ret$membership <- mml_disk_ref(datafile,x$cells,x$cells,ids,ret$checksums)
        ret$disk_dir <- dest
        tmp <- tempfile("index-",tmpdir=dest)
        saveRDS(ret,tmp,compress=FALSE)
        cp_publish(tmp,file.path(dest,"raw-index.rds"))
    }
    ret
}
MMLCheckpointStart <- function(graph, checkpoint_dir, workers=NULL, max_clusters=101,
    r_min=0, r_max=Inf, split_points="auto", parts=64L, cells=NULL, stop_after=Inf,
    memory_limit_mb=Inf, storage=c("auto","memory","disk"), output_dir=NULL, tile_mb=Inf) {
    x <- cp_config(graph,cells,r_min,r_max,split_points,parts,max_clusters)
    cp_run(checkpoint_dir,workers,stop_after,x,memory_limit_mb,match.arg(storage),output_dir,tile_mb)
}
MMLResume <- function(checkpoint_dir,workers=NULL,stop_after=Inf,memory_limit_mb=Inf,
                      storage=c("auto","memory","disk"),output_dir=NULL,tile_mb=Inf)
    cp_run(checkpoint_dir,workers,stop_after,NULL,memory_limit_mb,match.arg(storage),output_dir,tile_mb)
