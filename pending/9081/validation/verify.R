args <- commandArgs(TRUE)
.libPaths(c(args[1],.libPaths()))
suppressPackageStartupMessages(library(MML))
ref <- readRDS(file.path(args[2],"fit.rds"))
disk <- readRDS(file.path(args[3],"fit.rds"))
stopifnot(is.data.frame(ref$partitions),inherits(disk$partitions,"MMLDiskPartitions"))
fields <- c("scores","intervals","recommendation")
ok <- setNames(lapply(fields,function(k)identical(ref[[k]],disk[[k]])),fields)
stopifnot(all(unlist(ok)),identical(dimnames(ref$partitions),dimnames(disk$partitions)))
t <- proc.time()[["elapsed"]];n <- nrow(ref$partitions);P <- nrow(ref$scores)
blocks <- split(seq_len(P),ceiling(seq_len(P)/32))
hashes <- character(length(blocks)); k <- 0L
for (which in blocks) {
    a <- MMLReadPartitions(disk,partitions=which)
    b <- ref$partitions[,c(1L,which+1L),drop=FALSE]
    stopifnot(identical(a,b))
    k <- k+1L
    hashes[k] <- digest::digest(a,algo="sha256",serializeVersion=2L)
}
time <- proc.time()[["elapsed"]]-t
ok[["partitions"]] <- TRUE
sha <- setNames(lapply(fields,function(k)digest::digest(ref[[k]],algo="sha256",serializeVersion=2L)),fields)
sha$ordered_membership_blocks <- digest::digest(hashes,algo="sha256",serializeVersion=2L)
jsonlite::write_json(list(reference=basename(args[2]),identical=ok,sha256=sha,
                     batch=32L,groups=k,assignments=as.double(n)*P,seconds=time),
                     file.path(args[3],paste0("compare-",basename(args[2]),".json")),
                     auto_unbox=TRUE,pretty=TRUE,digits=NA)
cat("MATCH",basename(args[2]),n,P,time,"\n")
