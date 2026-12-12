args <- commandArgs(TRUE)
baseline <- args[1]=="old"
directory <- if(baseline) Sys.getenv("MML9078_LIB","../9078/lib") else Sys.getenv("MML9079_LIB","lib")
.libPaths(c(normalizePath(directory),.libPaths()))
suppressPackageStartupMessages({library(MML);library(Matrix);library(SeuratObject)})
fields <- c("partitions","intervals","scores","recommendation","queries","query_idents")
all_fields <- c(fields,"raw")
answers <- list()
skips <- early <- filtered <- compact <- 0L
for (i in 1:16) {
  set.seed(i+717L)
  n <- 3L+i%%7L
  values <- c(0,0,1,2,3,4)
  if (i%%4==1) values <- c(0,0,0.1,2^-90,0.5,1)
  if (i%%4==2) values <- c(0,0,2^57,2^58,2^59,1)
  w <- matrix(sample(values,n*n,TRUE),n)
  w[lower.tri(w,diag=TRUE)] <- 0
  if (i%%3==0) w[,n] <- 0
  if (i==16) w[] <- 0
  w<-w+t(w)
  cells<-paste0("c",seq_len(n))
  dimnames(w)<-list(cells,cells)
  obj<-CreateSeuratObject(Matrix(1,1,n,sparse=TRUE,dimnames=list("a",cells)))
  obj[["RNA_snn"]]<-as.Graph(as(Matrix(w,sparse=TRUE),"generalMatrix"))
  for (algorithm in 1:2) for(fxn in 1:2) for(merge in c(FALSE,TRUE)) {
    cap <- 1L+i%%3L
    ctl <- list(algorithm=algorithm,modularity.fxn=fxn,n.start=1L+i%%4L,n.iter=1L+i%%3L,
                random.seed=i-8L,group.singletons=merge,verbose=FALSE,
                resolution=c("0","1/7","13/14","1","2","99999"))
    run <- function(workers,retain) {
      if(!baseline)ctl$keep.raw<-retain
      MMLResults(suppressMessages(EnumerateLouvain(obj,"RNA_snn",workers=workers,
           split_points=if(workers==1L) character() else c("1/7","1/5","1","2","4"),
           r_max=Inf,max_clusters=cap,weights="stored",louvain_engine="seurat",seurat.control=ctl)))
    }
    a<-run(1L,TRUE)
    answers[[length(answers)+1L]]<-a[all_fields]
    if(!baseline){
      b<-run(2L,TRUE)
      brief<-run(2L,FALSE)
      stopifnot(identical(a[all_fields],b[all_fields]),is.null(brief$raw))
      a$queries$raw_partition[]<-NA_character_
      stopifnot(identical(a[fields],brief[fields]))
      skips<-skips+nrow(brief$settings$search_plan$certified_exclusions)
      early<-early+a$settings$search_plan$filtered_before_grouping
      filtered<-filtered+brief$settings$search_plan$filtered_traces
      compact<-compact+isTRUE(a$settings$search_plan$compact_weights)
    }
  }
}
if (baseline) saveRDS(answers,"validation/reference-small.rds") else {
  stopifnot(identical(answers,readRDS("validation/reference-small.rds")))
  jsonlite::write_json(list(configurations=length(answers),compact=compact,wide=length(answers)-compact,
    full_before_grouping=early,excluded_ranges=skips,filtered_traces=filtered,
    complete_identical=TRUE,reduced_final_equal=TRUE), "validation/edge-comparison.json",
    auto_unbox=TRUE,pretty=TRUE)
}
cat("passed",length(answers),"settings\n")
