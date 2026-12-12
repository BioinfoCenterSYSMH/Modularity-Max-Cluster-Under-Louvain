args <- commandArgs(TRUE)
root <- Sys.getenv("MML_TRIALS")
fields <- c("partitions","intervals","scores","recommendation","queries","query_idents")
full_fields <- c(fields,"raw")
same_reduced <- function(a,b) {
    stopifnot(is.null(b$raw),all(is.na(b$queries$raw_partition)))
    a$queries$raw_partition[] <- NA_character_
    stopifnot(identical(a[fields],b[fields]))
    TRUE
}
read_trial <- function(name){
    folder <- file.path(root,name)
    logs <- readLines(file.path(folder,"run.jsonl"))
    end <- jsonlite::fromJSON(tail(logs,1))
    stopifnot(isTRUE(end$exit==0L),identical(end$timeout,FALSE))
    fit <- readRDS(file.path(folder,"fit.rds"))
    t <- read.delim(file.path(folder,"timing.tsv"))
    stopifnot(t$n==406,nrow(fit$scores)==t$distinct,nrow(fit$intervals)==t$intervals,
              fit$settings$workers==1L,fit$settings$seurat.control$n.start==10L,
              fit$settings$seurat.control$n.iter==10L,fit$settings$seurat.control$random.seed==0L)
    list(fit=fit,meta=list(version=fit$settings$package_version,wall=t$wall,cpu=t$cpu,
         peak_commit_bytes=end$peak_commit,object_bytes=as.numeric(object.size(fit)),
         distinct=t$distinct,intervals=t$intervals,cap=as.character(t$cap),
         upper=as.character(t$rmax),plan=fit$settings$search_plan))
}
verify <- function(task) {
    a<-read_trial(task)
    b<-read_trial(paste0("v9079_",task))
    stopifnot(identical(a$fit[full_fields],b$fit[full_fields]))
    list(baseline=a$meta,candidate=b$meta,seven_fields_identical=TRUE,
         ratio=a$meta$wall/b$meta$wall,hash=digest::digest(a$fit[full_fields],algo="sha256"))
}
report <- list(single_worker=TRUE,starts=10L,iterations=10L,seed=0L,
    measured="Public call plus membership key generation, single run per graph and setting. Peak process commit includes R and its dependencies.",
    r1=verify("r1"),r5=verify("r5"))
full<-read_trial("v9079_full")
brief<-read_trial("v9079_compact")
raw<-full$fit$raw$partitions[-1]
count<-vapply(raw,function(v) {
    sizes<-tabulate(v)
    if(all(sizes==1))length(v) else sum(sizes>=2)
},integer(1))
stopifnot(sum(count>101)==full$meta$plan$filtered_before_grouping)
report$continuous<-list(default=full$meta,final_only=brief$meta,
    equal_final=same_reduced(full$fit,brief$fit),raw_labelings=length(count),
    max_retained=max(full$fit$scores$n_clusters),filtered=sum(count>101),
    more_than_101_raw=sum(vapply(raw,max,integer(1))>101),
    rescued_by_singleton_processing=sum(vapply(raw,max,integer(1))>101 & count<=101))
if("old-full" %in% args) report$full_comparison<-verify("full")
jsonlite::write_json(report,"validation/ten-starts.json",auto_unbox=TRUE,digits=NA,pretty=TRUE)
print(report$continuous[c("raw_labelings","max_retained","filtered","rescued_by_singleton_processing")])
print(brief$meta$plan$certified_exclusions)
