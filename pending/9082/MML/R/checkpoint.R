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
# Some connection/close failures are warnings in R. Do not turn a partially
# flushed file into a committed checkpoint by hashing its truncated contents.
cp_write_checked <- function(expr) {
    withCallingHandlers(expr,warning=function(w)
        stop("Cannot complete checkpoint write: ",conditionMessage(w),call.=FALSE))
}
cp_save <- function(x,d) {
    p <- file.path(d,"data.rds")
    cp_write_checked(saveRDS(x,p,version=2L,compress=FALSE))
    cp_write_checked(writeLines(cp_file(p),file.path(d,"sha256"),useBytes=TRUE))
    cp_files_ok(d)
}
cp_files_ok <- function(d) {
    # Preserve the original v1 file layout. A progress poll checks metadata
    # only. Re-hashing every large tile on each poll could stall the writer.
    if(!length(d)) return(invisible(TRUE))
    sizes <- file.size(file.path(d,"data.rds"))
    sums <- file.size(file.path(d,"sha256"))
    bad <- is.na(sizes) | sizes<14 | is.na(sums) | sums<64 | sums>66
    if(any(bad)) stop("Incomplete checkpoint files: ",d[which(bad)[1L]],call.=FALSE)
    invisible(TRUE)
}
cp_verified_file <- function(d) {
    cp_files_ok(d)
    p <- file.path(d,"data.rds"); h <- readLines(file.path(d,"sha256"),warn=FALSE)
    if (!identical(cp_file(p),h)) stop("Checkpoint checksum mismatch: ",d)
    p
}
cp_read <- function(d) readRDS(cp_verified_file(d))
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
cp_done <- function(d,h) {
    dirs <- file.path(d,cp_id(seq_along(h$lo)))
    done <- dir.exists(dirs)
    if(any(file.exists(dirs[!done]))) stop("A checkpoint tile path is not a directory.")
    cp_files_ok(dirs[done])
    done
}
# Validate the v1 payload structure before either native merger reads parallel
# arrays. A capped run may legitimately omit an interval, including a point.
cp_check_block <- function(tile,cap) {
    b <- tile$block; f <- b$intervals; k <- length(b$membership)
    fail <- function() stop("Invalid checkpoint payload in interval ",tile$index,call.=FALSE)
    if(!is.list(b$membership) || is.null(b$membership) || !is.character(b$numerators) ||
       k>.Machine$integer.max || length(b$numerators)!=k || anyNA(b$numerators) ||
       !is.data.frame(f) || !is.integer(f$partition) || !is.character(f$lower) ||
       !is.character(f$upper) || !is.logical(f$lower_closed) || !is.logical(f$upper_closed)) fail()
    m <- length(f$partition)
    if(m>.Machine$integer.max || m<k || any(lengths(f)!=m) || anyNA(f)) fail()
    if(!m) {
        if(cap==0L) fail()
        return(invisible(TRUE))
    }
    if(any(f$partition<1L | f$partition>k) || any(tabulate(f$partition,nbins=k)==0L) ||
       any(!nzchar(f$lower) | !nzchar(f$upper)) ||
       any(f$lower==f$upper & !(f$lower_closed & f$upper_closed))) fail()
    if(cap==0L && (f$lower[1L]!=tile$lo || !f$lower_closed[1L] ||
                    f$upper[m]!=tile$hi || f$upper_closed[m]!=tile$closed)) fail()
    if(m>1L) {
        touching <- f$upper[-m]==f$lower[-1L]
        before <- f$upper_closed[-m]; after <- f$lower_closed[-1L]
        if(any(touching & before & after) ||
           (cap==0L && (!all(touching) || !all(before | after)))) fail()
    }
    invisible(TRUE)
}
MMLCheckpointStatus <- function(checkpoint_dir) {
    d <- checkpoint_dir; h <- cp_header(d); done <- cp_done(d,h)
    cp_files_ok(file.path(d,"header","input"))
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
        if(length(list.files(d,pattern="^tile-[0-9]+$")))
            stop("Missing checkpoint header for existing tiles. Use a new checkpoint directory.")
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
    # A partially resumed run can spend hours before assembly. Verify existing
    # tiles first, once per resume (not per tile or progress poll). A fully
    # committed run goes straight to assembly, which already verifies each file.
    if(any(done) && !all(done) && limit>0)
        for(i in which(done)) cp_verified_file(file.path(d,cp_id(i)))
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
        committed <- FALSE
        on.exit(mml_close_writer(ag,datafile,committed),add=TRUE)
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
        cp_check_block(t,x$cap)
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
        cp_write_checked(saveRDS(ret,tmp,compress=FALSE))
        cp_publish(tmp,file.path(dest,"raw-index.rds"))
        committed <- TRUE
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
