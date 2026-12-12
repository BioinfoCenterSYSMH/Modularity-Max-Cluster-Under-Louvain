directory <- normalizePath("validation/zip-lib",mustWork=FALSE)
if (!dir.exists(directory)) dir.create(directory)
install.packages("downloads/MML_0.3.1.9079.zip",repos=NULL,type="win.binary",lib=directory)
.libPaths(c(directory,.libPaths()))
stopifnot(as.character(packageVersion("MML"))=="0.3.1.9079")
current<-getwd()
setwd("MML/tests")
for (test in c("seurat-cap.R","seurat-engine.R","seurat-reference.R"))
    source(test,local=new.env())
setwd(current)
one<-function(i,arm) sprintf("validation/repeat-%d-%s",i,arm)
trials<-lapply(seq_len(5),function(i){
    stem<-one(i,substr("BCCBA",i,i))
    list(data=readRDS(paste0(stem,".rds")),meta=jsonlite::fromJSON(paste0(stem,".json")))
})
ref<-trials[[5]]$data
fields<-c("partitions","intervals","scores","recommendation","queries","query_idents")
for(i in c(1,4))stopifnot(identical(ref[c(fields,"raw")],trials[[i]]$data[c(fields,"raw")]))
ref$queries$raw_partition[]<-NA_character_
for(i in c(2,3))stopifnot(identical(ref[fields],trials[[i]]$data[fields]))
summary<-list(complete_identical=TRUE,final_only_equal=TRUE,zip_smoke=TRUE,
    trials=lapply(trials,function(t)t$meta),
    note="Reproduction run. See paired.py for CPU affinity settings.")
jsonlite::write_json(summary,"validation/one-start.json",auto_unbox=TRUE,pretty=TRUE,digits=NA)
cat("ZIP tests, complete-output comparison and final-only comparison passed.\n")
