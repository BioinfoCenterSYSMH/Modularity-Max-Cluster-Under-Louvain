library(MML)
local({
    api <- asNamespace("MML")
    bad <- function(x, pattern = NULL) {
        err <- tryCatch({force(x); NULL},error = function(e) conditionMessage(e))
        stopifnot(is.character(err), length(err) == 1L)
        if (!is.null(pattern)) stopifnot(grepl(pattern,err,fixed=TRUE))
    }
    open <- function(path=tempfile()) api$disk_open_cpp(3L,"6",enc2utf8(path))
    b <- list(membership=list(c(1L,1L,2L),c(1L,2L,3L)),numerators=c("0","-1"),
              intervals=data.frame(partition=1:2,lower=c("0","1"),upper=c("1","Inf"),
                                   lower_closed=c(TRUE,TRUE),upper_closed=c(FALSE,FALSE)))
    # A block rejected after the first write cannot be committed or reused.
    w <- open()
    broken <- b
    broken$membership[[2L]][1L] <- NA_integer_
    bad(api$disk_add_cpp(w,broken),"member label")
    bad(api$disk_finish_cpp(w),"Inactive")
    bad(api$disk_add_cpp(w,b),"Inactive")
    broken <- b
    broken$intervals$upper_closed[1L] <- NA
    bad(api$disk_add_cpp(open(),broken),"Missing MML interval")
    broken <- b
    broken$intervals <- structure(list(partition=1:2,lower="0",upper=c("1","2"),
        lower_closed=c(TRUE,TRUE),upper_closed=c(FALSE,FALSE)),class="data.frame",row.names=1:2)
    bad(api$disk_add_cpp(open(),broken),"interval column lengths")
    broken <- b
    broken$intervals$upper[1L] <- "0"
    bad(api$disk_add_cpp(open(),broken),"interval endpoints")
    file <- tempfile()
    w <- open(file)
    stopifnot(identical(api$disk_add_cpp(w,b),1:2))
    done <- api$disk_finish_cpp(w)
    stopifnot(file.size(file)==24,identical(api$disk_read_cpp(enc2utf8(file),3L,2L,
                                               done$checksums[2L]),b$membership[[2L]]))
    # Validate the byte range before allocating a corrupt index's claimed size.
    bad(api$disk_read_cpp(enc2utf8(file),.Machine$integer.max,.Machine$integer.max,"0"),
        "addressing limits")
    bad(api$disk_read_cpp(enc2utf8(file),.Machine$integer.max,1L,"0"),"Truncated")
    writeBin(c(b$membership[[1L]],1L),file,size=4L,endian="little")
    bad(api$disk_read_cpp(enc2utf8(file),3L,2L,done$checksums[2L]),"Truncated")

    g <- list(n=4L,i=c(1L,2L,3L,1L),j=c(2L,3L,4L,4L),type=rep(1L,4L),
              values=1,overlap=1,k=1L)
    begin <- function(d) MMLCheckpointStart(g,d,workers=1L,max_clusters=Inf,
                                             split_points=c("1/2","1"),stop_after=1L)
    bad(api$cp_write_checked(warning("flush failure")),"checkpoint write")
    d <- tempfile()
    s <- begin(d)
    stopifnot(s$committed==1L,s$planned==3L)
    p <- file.path(d,"tile-000001","data.rds")
    bytes <- readBin(p,"raw",n=file.size(p))
    writeBin(rev(bytes),p)
    bad(MMLResume(d,workers=1L),"checksum mismatch")
    stopifnot(!dir.exists(file.path(d,"tile-000002")))
    writeBin(bytes,p)
    ok <- MMLResume(d,workers=1L,storage="memory")
    stopifnot(nrow(ok$intervals)>0L,MMLCheckpointStatus(d)$committed==3L)
    # A syntactically correct v1 checkpoint with a re-signed malformed
    # interval must not reach either native merge path.
    tile <- file.path(d,"tile-000001")
    t <- api$cp_read(tile)
    t$block$intervals$upper_closed[nrow(t$block$intervals)] <- TRUE
    api$cp_save(t,tile)
    for(mode in c("disk","memory"))
        bad(MMLResume(d,workers=1L,storage=mode,output_dir=tempdir()),"checkpoint payload")
    d <- tempfile()
    begin(d)
    dir.create(file.path(d,"tile-000002"))
    bad(MMLCheckpointStatus(d),"Incomplete checkpoint")
    bad(MMLResume(d,workers=1L),"Incomplete checkpoint")
    d <- tempfile()
    dir.create(file.path(d,"tile-000001"),recursive=TRUE)
    bad(begin(d),"Missing checkpoint header")
    stopifnot(!dir.exists(file.path(d,"header")))
})
