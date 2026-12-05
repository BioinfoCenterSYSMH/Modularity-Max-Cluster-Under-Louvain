# Frozen Ozel adapter. All source files remain read-only. This script does not start the missing work.
a=commandArgs(TRUE);stopifnot(length(a)==4L)
.libPaths(c(normalizePath(a[1]),.libPaths()));library(MML);stopifnot(as.character(packageVersion("MML"))=="0.3.1.9077.1")
gf=a[2]; audit=a[3]; d=a[4]
cf=file.path(audit,"cells.txt"); mf=file.path(audit,"candidate_import_manifest.json")
sha=function(p)digest::digest(file=p,algo="sha256")
stopifnot(sha(mf)=="43ceb14f899555cb8ca01642068c0d54e5ba2aed74be4d452cc4cddb9747ae37",sha(cf)=="573d3bb5a381756e170e72c50337dc2bfc1aa4c782b1037c55a6a481b629a4f9",sha(gf)%in%c("d9f23e8d6ada299985900fcd558a9d20850f0086b6ab48b62d856d73e3b6c065","e6d895d48924d857f97e75133ec01b5034877747f30577b02b8f73820354144f"))
meta=jsonlite::fromJSON(mf);w=meta$windows;g=readRDS(gf);if(is.null(g$type))g$type=g$types
cells=readLines(cf);stopifnot(length(cells)==44256L,g$n==44256L,g$k==30L,length(g$i)==8205540L)
if(!is.null(g$cells))stopifnot(identical(g$cells,cells))
# Place additional durable cuts only in the seven unsolved gaps.
cfg=MML:::cp_config(g,cells,0,Inf,"auto",512L,Inf); pl=MML:::cp_plan(cfg)
cuts=MML:::resolution_ranges_cpp(unique(c(pl$lo[-1L],w$lower[-1L],w$upper)),"Inf")$split_points
all=c("0",cuts);keep=rep(TRUE,length(all))
for(i in seq_len(nrow(w))){a0=match(w$lower[i],all);b0=match(w$upper[i],all);stopifnot(!is.na(a0),!is.na(b0));keep[seq_along(keep)>a0&seq_along(keep)<b0]=FALSE}
cuts=all[keep & all!="0"];rm(pl);gc()
s=MMLCheckpointStart(g,d,workers=1,max_clusters=Inf,split_points=cuts,cells=cells,stop_after=0)
h=MML:::cp_header(d);lk=filelock::lock(file.path(d,"writer.lock"),timeout=0);stopifnot(!is.null(lk))
receipts=list()
for(i in seq_len(nrow(w))){
 src=file.path(audit,w$file[i]);stopifnot(sha(src)==w$sha256[i])
 z=readRDS(src); ix=which(h$lo==w$lower[i]&h$hi==w$upper[i]);stopifnot(length(ix)==1L,ix<length(h$lo))
 b=list(membership=lapply(seq_len(ncol(z$membership)),function(j)z$membership[,j]),intervals=z$intervals,numerators=MML:::cp_score_numerators_cpp(z$scores$modularity_exact,h$total),scheduler=list(worker_busy_seconds=numeric(),root_jobs=numeric(),branch_jobs=numeric()))
 check=MML:::cp_merge_open_cpp(g$n,h$total);MML:::cp_merge_add_cpp(check,b);rt=MML:::cp_merge_finish_cpp(check)
 stopifnot(identical(do.call(cbind,rt$membership),z$membership),identical(rt$intervals,z$intervals),identical(rt$scores,z$scores),identical(rt$recommendation,z$recommendation))
 f=b$intervals;last=nrow(f);stopifnot(f$lower[1]==h$lo[ix],f$lower_closed[1],f$upper[last]==h$hi[ix],f$upper_closed[last])
 singleton=f$lower[last]==f$upper[last];if(singleton)f=f[-last,,drop=FALSE] else f$upper_closed[last]=FALSE
 ids=unique(f$partition);f$partition=match(f$partition,ids);b$membership=b$membership[ids];b$numerators=b$numerators[ids];b$intervals=f
 item=list(id=h$id,index=ix,lo=h$lo[ix],hi=h$hi[ix],closed=FALSE,block=b,source_sha256=w$sha256[i])
 target=file.path(d,MML:::cp_id(ix));if(!dir.exists(target)){
   tmp=MML:::cp_new(d,".import-");MML:::cp_save(item,tmp);MML:::cp_publish(tmp,target)
 }else stopifnot(identical(MML:::cp_read(target),item))
 receipts[[i]]=list(index=ix,source=w$file[i],full_four_tables_checked=TRUE,right_singleton_recomputed_by_next_tile=singleton,source_hash=w$sha256[i])
}
filelock::unlock(lk);s=MMLCheckpointStatus(d);stopifnot(s$committed>=7)
jsonlite::write_json(list(graph_sha=sha(gf),axis_sha=sha(cf),planned=s$planned,imported=receipts),paste0(d,"-audit.json"),auto_unbox=TRUE,pretty=TRUE)
