args <- commandArgs(TRUE)
root <- normalizePath(args[1],winslash="/")
readf <- function(name) readRDS(file.path(root,paste0(name,".rds")))
report <- list()
for(case in c("chung","organoid","nk")) {
  files <- list.files(root,pattern=paste0("^",case,"-w[0-9]+-[0-9]+-[AB]\\.rds$"),full.names=TRUE)
  first <- readRDS(files[1])
  expected_calls <- switch(case, chung=6L, organoid=4L, nk=2L)
  stopifnot(length(files)==expected_calls,length(first)==7L,
            all(vapply(files,function(x)identical(readRDS(x),first),logical(1))))
  report[[case]] <- list(calls=length(files),rows=nrow(first$partitions),partitions=ncol(first$partitions)-1L,
                         intervals=nrow(first$intervals),seven_fields_identical=TRUE)
}
cases <- readf("small-new")
stopifnot(length(cases)==48L,identical(cases,readf("small-old")))
report$small_graph_settings <- length(cases)
data_dir <- "D:/SUN/MML_grid_challenge_20261212"
z <- readf("chung-w1-2-B")
spans <- read.delim(file.path(data_dir,"nativeChung/spans.tsv"),colClasses="character")
# The independently frozen table uses [0.01,0.1]. Clip only the first lower endpoint.
ints <- tail(z$intervals,nrow(spans))
stopifnot(identical(z$queries$partition[z$queries$resolution=="1/100"],ints$partition[1]))
ints$lower[1] <- "1/100"; ints$lower_closed[1] <- TRUE
for(k in c("lower","upper","lower_closed","upper_closed"))
  stopifnot(identical(as.character(ints[[k]]),spans[[k]]))
canon <- function(v) match(v,unique(v))
reference <- readRDS(file.path(data_dir,"nativeChung/seurat.rds"))
for(i in seq_len(nrow(spans))) stopifnot(identical(canon(z$partitions[[ints$partition[i]]]),
                      canon(reference$membership[,as.integer(spans$partition[i])])))
half <- canon(z$query_idents[[3L]])
truth <- readRDS(file.path(data_dir,"Chung/frozen.rds"))$y
t <- table(half,truth)
pair <- function(v) sum(v*(v-1)/2)
ex <- pair(rowSums(t))*pair(colSums(t))/pair(sum(t))
ari <- (pair(t)-ex)/((pair(rowSums(t))+pair(colSums(t)))/2-ex)
stopifnot(length(unique(half))==4L,abs(ari-.378936895026157)<1e-12)
report$chung_frozen <- list(intervals=nrow(ints),exact_bounds=TRUE,memberships=TRUE,r="1/20",groups=4,ARI=ari)
nk <- readf("nk-w1-1-B")
lab <- canon(nk$query_idents[[2L]])
expected <- read.delim(file.path(data_dir,"nk_native/d17_k15.tsv"))
hash <- digest::digest(lab,algo="sha256")
matches <- hash == expected$pid[expected$r==.785]
stopifnot(isTRUE(matches))
report$nk_native <- list(resolution="157/200",exact_optimizer_label_hash=hash,
                        native_label_hash=expected$pid[expected$r==.785],same=matches)
jsonlite::write_json(report,file.path(root,"comparison.json"),pretty=TRUE,auto_unbox=TRUE,digits=NA)
