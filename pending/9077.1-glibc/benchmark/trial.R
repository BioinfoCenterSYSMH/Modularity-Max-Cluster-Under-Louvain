args<-commandArgs(TRUE); idx<-as.integer(args[1]); tag<-args[2]; mode<-args[3]
library(MML);dyn.load("/work/glibc_heaps.so")
stopifnot(as.character(packageVersion("MML"))=="0.3.1.9077.1",mode%in%c("reference","trial"))
heaps<-function().Call("count_glibc_heaps")
h<-readRDS("/work/header.rds"); lo<-h$lo[idx];hi<-h$hi[idx];workers<-if(mode=="reference") 1L else 10L
d<-file.path("/work/results",tag);stopifnot(dir.create(d))
arena0<-heaps();full0<-proc.time()
g<-readRDS("/graph/triangle.rds")
stopifnot(g$n==44256L,length(g$i)==8205540L,g$k==30L)
pl<-MML:::cp_open_cpp(g,lo,"Inf",hi,2L,0L)
stopifnot(pl$lo[1]==lo,pl$hi[1]==hi,pl$total==h$total)
t<-proc.time(); b<-MML:::cp_tile_cpp(pl$handle,1L,workers); t1<-proc.time()
stopifnot(identical(b$intervals$lower[1],lo),b$intervals$lower_closed[1],
    identical(tail(b$intervals$upper,1),hi),!tail(b$intervals$upper_closed,1))
# Same durable write and exact merge on both sides. Exclude the later independent validation from timing.
w<-MML:::cp_new(d,"work-");MML:::cp_save(list(id=h$id,index=idx,lo=lo,hi=hi,closed=FALSE,block=b),w)
td<-file.path(d,MML:::cp_id(idx));MML:::cp_publish(w,td);t2<-proc.time()
sealed<-MML:::cp_read(td); ag<-MML:::cp_merge_open_cpp(g$n,h$total)
MML:::cp_merge_add_cpp(ag,sealed$block); rr<-MML:::cp_merge_finish_cpp(ag)
full1<-proc.time(); rss<-as.numeric(sub("^VmHWM:[[:space:]]*([0-9]+).*","\\1",grep("^VmHWM",readLines("/proc/self/status"),value=TRUE)))
after<-heaps()
f<-rr[c("membership","intervals","scores","recommendation")];ref<-file.path("/work/results",paste0("reference-",idx,".rds"))
if(mode=="reference"){stopifnot(!file.exists(ref));saveRDS(f,ref,compress=FALSE)} else stopifnot(identical(f,readRDS(ref)))
sch<-b$scheduler
stat<-list(index=idx,lo=lo,hi=hi,mode=mode,workers=workers,arena_max=Sys.getenv("MALLOC_ARENA_MAX"),heaps_before=arena0,heaps_after=after,
    dll_sha256=digest::digest(file=getLoadedDLLs()[["MML"]][["path"]],algo="sha256"),full_wall_s=unname((full1-full0)[3]),
    full_cpu_s=sum((full1-full0)[1:2]),native_s=unname((t1-t)[3]),pool_s=sch$pool_wall_seconds,
    save_s=unname((t2-t1)[3]),merge_s=unname((full1-t2)[3]),prep_s=unname((t-full0)[3]),
    native_cpu_s=sum((t1-t)[1:2]),pool_busy=sch$worker_busy_seconds,root_jobs=sch$root_jobs,branch_jobs=sch$branch_jobs,
    prefix_received=sch$prefix_jobs_received,peak_rss_kib=rss,partitions=length(f$membership),intervals=nrow(f$intervals),
    four_identical=TRUE,reference_sha256=digest::digest(file=ref,algo="sha256"))
jsonlite::write_json(stat,file.path(d,"result.json"),pretty=TRUE,digits=10,auto_unbox=TRUE)
cat(tag,stat$full_wall_s,stat$native_s,rss,after,stat$partitions,stat$intervals,"\n")
