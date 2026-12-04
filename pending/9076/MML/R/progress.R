# A new exclusive directory per call. Mark completion only after the requested
# result exists, including publication of the optional RDS.
MMLMonitored <- function(object, progress_dir, ..., save_result=FALSE) {
    args <- list(...)
    if (!is.null(args$louvain_engine) && !identical(args$louvain_engine,"simple"))
        stop("This progress journal supports the Simple engine.")
    if (!dir.create(progress_dir,recursive=TRUE,showWarnings=FALSE)) stop("Use a new progress directory.")
    dir <- normalizePath(progress_dir,winslash="/")
    journal <- file.path(dir,"coverage.tsv")
    meta <- list(format="mml-progress-1",version="9076",cells=ncol(object),
        workers=if(is.null(args$workers)) NA_integer_ else args$workers,
        pid=Sys.getpid(),start_ms=as.numeric(Sys.time())*1000,
        cap=if(is.null(args$max_clusters)) "101" else as.character(args$max_clusters),
        domain=if(is.null(args$r_max)) "Inf" else as.character(args$r_max))
    jsonlite::write_json(meta,file.path(dir,"run.json"),auto_unbox=TRUE,digits=14)
    old <- Sys.getenv("MML_COVERAGE_FILE",unset=NA_character_)
    on.exit(if(is.na(old)) Sys.unsetenv("MML_COVERAGE_FILE") else Sys.setenv(MML_COVERAGE_FILE=old))
    Sys.setenv(MML_COVERAGE_FILE=journal); ok<-FALSE
    on.exit(if(!ok) file.create(file.path(dir,"interrupted")),add=TRUE)
    result <- do.call(EnumerateLouvain,c(list(object=object),args))
    if(isTRUE(save_result)){
      saveRDS(result,file.path(dir,"working.rds"))
      if(!file.rename(file.path(dir,"working.rds"),file.path(dir,"result.rds")))stop("Output publication failed.")
    }
    line<-format(as.numeric(Sys.time())*1000,scientific=FALSE,digits=16)
    writeLines(line,file.path(dir,"end.tmp"))
    if(!file.rename(file.path(dir,"end.tmp"),file.path(dir,"complete")))stop("Completion receipt failed.")
    ok<-TRUE;result
}
