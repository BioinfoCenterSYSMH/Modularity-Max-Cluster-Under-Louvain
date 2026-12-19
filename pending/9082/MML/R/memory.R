# Memory is in MiB. These are planning estimates, not upper bounds on
# the number of distinct partitions. Recheck the actual retained columns.
mml_limit <- function(x, name) {
    if (!is.numeric(x) || length(x)!=1L || is.object(x) || !is.null(dim(x)) || is.na(x) || x<=0)
        stop(name, " must be positive (MiB) or Inf.",call.=FALSE)
    as.double(x)
}
# Planning only. Never convert the bounds used by the optimizer to double.
mml_columns <- function(n,m,simple,upper) {
    if(m==0 || upper=="0") return(1)
    full <- if(simple) 5*n else 8*n
    if(!simple || upper=="Inf") return(full)
    parts <- as.numeric(strsplit(upper,"/",fixed=TRUE)[[1L]])
    if(!all(is.finite(parts))) return(full)
    r <- if(length(parts)==2L) parts[1L]/parts[2L] else parts[1L]
    min(full,5*(ceiling(sqrt(n))+ceiling(r*(2*m/n))))
}
mml_plan <- function(n, m, workers, engine="simple", memory_limit_mb=Inf,
                     storage="auto",tile_mb=Inf, output_n=n, queries=0,history=NULL,
                     upper="Inf", resident=NULL) {
    limit <- mml_limit(if(is.function(memory_limit_mb)) memory_limit_mb() else memory_limit_mb,
                       "memory_limit_mb")
    tile_mb <- mml_limit(tile_mb,"tile_mb")
    sys <- mml_resources()
    if (!sys$rss_known && is.finite(limit))
        stop("A process memory limit requires a working RSS probe.")
    room <- max(0,min(sys$available_mb,limit-sys$rss_mb))
    if (!is.finite(room)) room <- 1024
    mib <- 1048576
    n <- as.double(n); m <- as.double(m)
    simple <- engine=="simple"
    threads <- min(sys$cores,interval_worker_count(workers))
    # Graph copies at construction, index tables and a worker's local graph,
    # state and caches. Reserve the query table even in file-backed mode.
    heap <- (72*m+160*n+16*output_n*queries)/mib
    base <- 10+(448*m+1200*n)/mib+heap
    worker <- 2+((if(simple) 156 else 260)*m+2048*n)/mib
    pairs <- !is.null(resident$pair_breakpoints)
    if(!is.null(resident)) {
        # The native graph was built once. Only credit growth already
        # reflected in RSS, up to part of the original graph allowance.
        base <- base-min(max(0,sys$rss_mb-resident$before),(256*m+960*n)/mib)
        # Pair-only scans walk the stored weight classes and never create
        # a Louvain move workspace or a branch state.
        if(pairs) worker <- 2+(128*n+32*m)/mib
    }
    col <- (4*n+320)/mib
    predicted <- mml_columns(n,m,simple,upper)
    if(pairs) predicted <- 1+resident$pair_breakpoints
    columns <- predicted*col
    copies <- (if(simple) 2.5 else 6)*max(1,output_n/n)
    head <- room*0.80
    free <- max(0,head-base)
    vectors <- max(0,0.8*sys$vector_free_mb-heap)
    reserve <- 4*col*copies
    feasible <- min(threads,floor((free-reserve)/worker))
    if(feasible<1 || vectors<reserve)
        stop(sprintf(paste0("MML memory preflight: insufficient headroom (%.1f MiB available, ",
                     "%.1f MiB estimated minimum additional space, R vector heap %.1f MiB free). ",
                     "Free memory or raise the process/job limit."),room,
                     (base+worker+reserve)/0.8,sys$vector_free_mb),call.=FALSE)
    est <- base+worker*threads+columns*copies
    fit <- min(feasible,floor((free-columns*copies)/worker))
    possible <- fit>=1 && columns*copies <= vectors && columns<=tile_mb
    mode <- if(storage=="auto") {
        if(possible && fit==feasible) "memory" else "disk"
    } else storage
    w <- as.integer(if(mode=="memory" && possible) fit else feasible)
    choice <- "estimate"
    if(!is.null(history)){
        fields <- c("workers","elapsed","extra_mb")
        if(!is.data.frame(history) || anyDuplicated(names(history)) ||
           !all(c(fields,"storage") %in% names(history)) ||
           !all(vapply(history[fields],function(x) is.numeric(x)&&is.null(dim(x)),logical(1))) ||
           !(is.character(history$storage)||is.factor(history$storage)) || !is.null(dim(history$storage)) ||
           !all(is.finite(as.matrix(history[fields])) & as.matrix(history[fields])>0) ||
           !all(history$storage %in% c("memory","disk")) ||
           any(history$workers!=floor(history$workers)))
            stop("Supply comparable completed runs with storage, workers, elapsed and extra_mb.")
        ok <- history$workers<=feasible
        if(storage!="auto") ok <- ok & history$storage==storage
        for(key in intersect(c("n","edges","engine"),names(history))) {
            if(!is.atomic(history[[key]]) || !is.null(dim(history[[key]])))
                stop("Invalid MML history field: ",key)
            ok <- ok & history[[key]]==switch(key,n=n,edges=m,engine=engine)
        }
        if("r_max" %in% names(history)) {
            if(!is.atomic(history$r_max)||!is.null(dim(history$r_max)))
                stop("Invalid MML history field: r_max")
            bounds <- vapply(seq_len(nrow(history)),function(i) {
                v <- history$r_max[i]
                if(is.factor(v)) v <- as.character(v)
                resolution_ranges_cpp(character(),resolution_text(v,"r_max"))$r_max
            },character(1))
            ok <- ok & bounds==upper
        }
        z <- history[which(ok),,drop=FALSE]
        group <- split(seq_len(nrow(z)),paste(z$storage,z$workers))
        times <- vapply(group,function(i) {
            peak <- max(z$extra_mb[i])
            # A measured memory run can displace the rough column forecast.
            # Retain both the heap and per-tile guards, even for measured runs.
            if(peak>head || (z$storage[i[1L]]=="memory" &&
               (peak>vectors || (!is.infinite(tile_mb) && columns>tile_mb)))) return(Inf)
            stats::median(z$elapsed[i])
        },numeric(1))
        if(any(is.finite(times))){
            i <- group[[which.min(times)]][1L]
            w <- as.integer(z$workers[i]); mode <- as.character(z$storage[i])
            choice <- "measured"
        }
    }
    extra <- max(0,free-worker*w)
    # Respect tighter pre-existing optional cache limits. This value is
    # shared by all native workers, and only applies to Simple.
    configured <- Sys.getenv("MML_OPTIONAL_MEMORY_MIB","512")
    if(!nzchar(configured)) configured <- "512"
    if(simple && (!grepl("^[0-9]+$",configured) || !is.finite(as.numeric(configured))))
        stop("Invalid MML_OPTIONAL_MEMORY_MIB.")
    cache <- if(simple && !pairs) min(as.numeric(configured),floor(max(0,
        extra-if(mode=="memory" && possible) columns*copies else reserve)*0.25)) else 0
    budget <- min(tile_mb,(extra-cache)/copies,vectors/copies)
    if(budget<col) stop("MML: tile_mb or free memory cannot hold one partition.")
    list(n=n,edges=m,workers=w,storage=mode,budget_mb=budget,ceiling_mb=sys$rss_mb+room*0.92,
         headroom_mb=room,vector_free_mb=sys$vector_free_mb,rss_mb=sys$rss_mb,
         estimated_peak_mb=sys$rss_mb+est,estimated_columns=predicted,planned_r_max=upper,
         estimated_output_mb=columns,optional_cache_mb=cache,
         worker_mb=worker,graph_mb=base,requested_workers=interval_worker_count(workers),
         detected=sys,expected_to_fit=possible,selection=choice)
}
MMLMemoryPlan <- function(object,graph=NULL,workers=NULL,louvain_engine=c("simple","seurat"),
                          memory_limit_mb=Inf,storage=c("auto","memory","disk"),tile_mb=Inf,history=NULL,
                          r_max=Inf) {
    engine <- match.arg(louvain_engine)
    mode <- match.arg(storage)
    if(length(r_max)!=1L) stop("r_max must be a single upper limit.")
    upper <- resolution_ranges_cpp(character(),resolution_text(r_max,"r_max"))$r_max
    if(inherits(object,"Seurat")){
        axis <- ncol(object)
        if(is.null(graph)){
            graph <- paste0(SeuratObject::DefaultAssay(object),"_snn")
            graphs <- SeuratObject::Graphs(object)
            if(!graph %in% graphs){
                graph <- grep("snn$",graphs,value=TRUE,ignore.case=TRUE)
                if(length(graph)!=1L) stop("Specify a graph name.")
            }
        }
        object <- object[[graph]]
    } else axis <- NULL
    if(inherits(object,"sparseMatrix")){
        n <- nrow(object)
        if(n!=ncol(object) || n<1L) stop("Expected a nonempty square SNN.")
        if(!"x" %in% methods::slotNames(object) || !is.numeric(object@x) ||
           any(!is.finite(object@x)) || any(object@x<0))
            stop("Expected finite nonnegative numeric sparse weights.")
        m <- as.double(Matrix::nnzero(object)-sum(Matrix::diag(object)!=0))/2
    } else if(is.list(object) && !is.null(object$n) && !is.null(object$i)){
        n <- cp_int(object$n,"n"); m <- length(object$i)
    } else stop("Expected a Seurat object, numeric sparse graph or MML triangle.")
    p <- mml_plan(n,m,workers,engine,memory_limit_mb,mode,tile_mb,
                  output_n=if(is.null(axis)) n else axis,history=history,upper=upper)
    if(!p$expected_to_fit) message("MML: the projected result exceeds the in-memory plan. Selected ",p$storage,".")
    p
}
mml_outdir <- function(output_dir) {
    if(is.null(output_dir)) {
        output_dir <- tempdir()
        message("MML: temporary disk storage expires with this R session. Set output_dir for persistent results.")
    }
    if(!is.character(output_dir)||length(output_dir)!=1L||is.na(output_dir)||!nzchar(output_dir))
        stop("Supply a writable output_dir.")
    if(!dir.exists(output_dir) && !dir.create(output_dir,recursive=TRUE,showWarnings=FALSE))
        stop("Cannot create output_dir: ",output_dir)
    enc2utf8(normalizePath(cp_new(output_dir,"MML-"),winslash="/",mustWork=TRUE))
}
mml_is_budget <- function(e) grepl("MML_TILE_LIMIT:|MML_MEMORY_PRESSURE:",conditionMessage(e))
# Each writer opens a brand new file exclusively in a new private directory.
# Only its own uncommitted file can be discarded on a handled error/interrupt.
mml_close_writer <- function(writer,file,committed) {
    disk_abort_cpp(writer)
    if(!committed && file.exists(file) && !dir.exists(file))
        suppressWarnings(file.remove(file))
    invisible(NULL)
}
mml_run <- function(plan, settings, direct, disk) {
    reason <- NULL
    if(plan$workers < plan$requested_workers)
        message("MML: selected up to ", plan$workers," workers from ",plan$requested_workers,
                " requested under the current CPU and memory limits.")
    if(plan$storage=="memory"){
        if(!plan$expected_to_fit) message("MML: projected memory exceeds the plan. The guarded search may stop early.")
        out <- tryCatch(direct(plan),error=function(e){
            if(settings$storage!="auto" || !mml_is_budget(e)) stop(e)
            reason <<- sub(":.*","",conditionMessage(e))
            NULL
        })
        if(!is.null(out)) return(out)
        gc(verbose=FALSE)
        message("MML: the in-memory search reached its planning allowance. Retrying with disk storage.")
    }
    if(settings$storage=="auto") message("MML: using disk-backed membership to limit memory growth.")
    result <- disk()
    result$search_plan$fallback_reason <- reason
    result
}
# A failed native scan has not written its columns. Retry only that scan.
# Every child inherits its parent's right endpoint policy; the shared
# boundary belongs to the right child. Never retry an I/O failure.
mml_tiles <- function(lo,hi,last_closed,planfun,scan) {
    records <- list(); splits <- 0L; retries <- 0L; maxw <- 0L
    retry_s <- 0
    run <- function(l,h,closed,depth=0L) {
        w <- Inf
        repeat {
            p <- planfun()
            # Each worker needs room for a few columns even on a constant
            # path. Avoid retrying a crowded window solely to reduce copies.
            capacity <- floor(p$budget_mb*1048576/(4*p$n+320))
            p$workers <- as.integer(min(w,p$workers,max(1,floor(capacity/4))))
            t <- proc.time()[["elapsed"]]
            out <- tryCatch(scan(l,h,closed,p),error=function(e){
                if(!mml_is_budget(e)) stop(e)
                e
            })
            if(!inherits(out,"error")) break
            retries <<- retries+1L
            retry_s <<- retry_s+(proc.time()[["elapsed"]]-t)
            gc(verbose=FALSE)
            if(grepl("MML_MEMORY_PRESSURE:",conditionMessage(out),fixed=TRUE)) {
                if(p$workers==1L) stop(out)
                w <- max(1L,floor(p$workers/2))
                next
            }
            # Too many distinct results: immediately split the r domain.
            # Repeating the same interval with one worker usually produces
            # the same table and exhausts the same result allowance.
            # A point at the finite closed right endpoint can be the only
            # extra column. No sequence of strict midpoints isolates it.
            if(closed && h!="Inf" && l!=h && splits<65536L &&
               (capacity<2 || depth>=47L)) {
                splits <<- splits+1L
                run(l,h,FALSE,depth+1L); run(h,h,TRUE,depth+1L)
                return(invisible(NULL))
            }
            mid <- tile_mid_cpp(l,h)
            if(depth>=48L || splits>=65536L || !nzchar(mid))
                stop("MML: cannot safely subdivide this window further. Increase tile_mb or memory_limit_mb.")
            splits <<- splits+1L
            run(l,mid,FALSE,depth+1L); run(mid,h,closed,depth+1L)
            return(invisible(NULL))
        }
        used <- if(is.null(out$used)) length(out$scheduler$worker_busy_seconds) else out$used
        maxw <<- max(maxw,used)
        records[[length(records)+1L]] <<- data.frame(lower=l,upper=h,upper_closed=closed,
            allowed=p$workers,used=used,headroom_mb=p$headroom_mb,budget_mb=p$budget_mb,
            partitions=out$count,elapsed=proc.time()[["elapsed"]]-t)
        invisible(NULL)
    }
    for(i in seq_along(lo)) run(lo[i],hi[i],i==length(lo)&&last_closed)
    list(tiles=if(length(records)) do.call(rbind,records) else data.frame(),
         splits=splits,retries=retries,retry_seconds=retry_s,workers=maxw)
}
mml_simple_disk <- function(g,vertices,cells,points,upper,cap,settings,p) {
    # Leave space for skewed intervals and the graph's resident allocation.
    # Within a tile the native queue still shares all available workers.
    units <- as.integer(min(1024,max(4,ceiling(p$estimated_output_mb/p$budget_mb*4))))
    pl <- cp_open_cpp(g,"0",upper,points,units,cap)
    pair_count <- pl$metadata$pair_breakpoints
    resident <- list(before=p$rss_mb,pair_breakpoints=pair_count)
    if(identical(points,"auto") && length(pl$lo)) {
        if(!is.null(pair_count))
            units <- as.integer(min(1024,max(2,ceiling(2*(1+pair_count)*
                ((4*as.double(g$n)+320)/1048576)/p$budget_mb))))
        cuts <- transfer_cuts_cpp(pl$handle,units)
        if(length(cuts)){
            pl$lo <- c("0",cuts)
            pl$hi <- c(cuts,tail(pl$hi,1L))
        }
    }
    d <- mml_outdir(settings$output_dir)
    f <- file.path(d,"membership.bin")
    writer <- disk_open_cpp(g$n,pl$total,f)
    complete <- FALSE
    on.exit(mml_close_writer(writer,f,complete))
    info <- mml_tiles(pl$lo,pl$hi,pl$last_closed,function() settings$replan(resident),
        function(l,h,closed,q) bounded_tile_cpp(pl$handle,l,h,closed,q$workers,
                                               q$budget_mb,q$ceiling_mb,writer))
    path <- disk_finish_cpp(writer)
    ids <- if(length(path$checksums)) paste0("P",seq_along(path$checksums)) else character()
    path$membership <- mml_disk_ref(f,vertices,cells,ids,path$checksums)
    path$disk_dir <- d
    path$search_plan <- pl$metadata
    path$search_plan$effective_workers <- info$workers
    path$search_plan$scan_split_points <- info$tiles$lower[-1L]
    info$initial_tiles <- length(pl$lo)
    path$search_plan$allocation <- info
    complete <- TRUE
    path
}
