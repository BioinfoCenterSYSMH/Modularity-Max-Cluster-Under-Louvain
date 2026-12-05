a<-commandArgs(TRUE)
dirs<-list.dirs(a[1],full.names=TRUE,recursive=FALSE)
cases<-grep("/(kill|graceful)-",dirs,value=TRUE)
stopifnot(length(cases)==2L)
counts<-lapply(cases,function(d){
    f<-list.files(d,"^tile-",full.names=TRUE)
    m<-lapply(f,function(x)readRDS(file.path(x,"data.rds"))$block$scheduler)
    stopifnot(all(vapply(m,function(a)"prefix_jobs_received"%in%names(a),logical(1))))
    list(committed=length(m), prefix_transfers=sum(unlist(lapply(m,"[[","prefix_jobs_received"))),
         max_active_workers=max(vapply(m,function(s)sum(s$root_jobs+s$branch_jobs>0),integer(1))))
})
names(counts)<-sub("-.*","",basename(cases))
jsonlite::write_json(counts,a[2],pretty=TRUE,auto_unbox=TRUE)
