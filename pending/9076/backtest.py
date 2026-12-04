"""Use prior finished profiles only. Final test time selects evaluation instants; the estimator sees the prefix."""
from pathlib import Path
import sys,statistics as st,json,csv,datetime
d=Path(__file__).resolve().parent;sys.path.insert(0,str(d/'MML/inst/engineering'))
from mml_progress import readrun,snapshot,forecast
def obs(p):
 m,e,_,end=readrun(p);assert end;return m,e,end
def profile(p):
 m,e,end=obs(p);t0=m['start_ms'];leaves=0;cpu=0;curve=[]
 for ms,rows in __import__('itertools').groupby(e,key=lambda x:x[0]):
  for _,f in rows:
   if f[0]=='leaf':leaves+=1
   if f[0]=='rootcpu':cpu+=int(f[7])/1e9
  if not curve or leaves/m['cells']>curve[-1][0]:curve.append([leaves/m['cells'],max(.001,(ms-t0)/1000),cpu])
 s=snapshot(m,e,end,end);assert s['all_points_solved'] and s['roots_done']==s['roots_total'] and s['job_complete']
 return {k:m[k] for k in ['cells','workers','version','cap','domain']}|dict(seconds=(end-t0)/1000,curve=curve,enum_cpu=cpu,family=p.name.split('-')[0],end_ms=end)
def quantify(t,truth,q):
 if not q:return dict(issued=False)
 eta=q['remaining_s'];lo,hi=q['range_s'];v=t/(t+truth)*100
 return dict(issued=True,eta=eta,truth=truth,abs_err=abs(eta-truth),relative_err=abs(eta-truth)/truth,pp_err=abs(q['pct']-v),covered=lo<=truth<=hi,range=[lo,hi],estimated_pct=q['pct'])
def summary(rows):
 out={}
 for p in [.1,.2,.4,.6,.8,'all']:
  a=[x for x in rows if p=='all' or x['checkpoint']==p];b=[x for x in a if x['issued']]
  out[str(p)]=dict(trials=len(a),issued=len(b),mae_wall_s=st.mean(x['abs_err'] for x in b) if b else None,median_relative_error=st.median(x['relative_err'] for x in b) if b else None,mean_abs_pctpoint_error=st.mean(x['pp_err'] for x in b) if b else None,empirical_coverage=st.mean(x['covered'] for x in b) if b else None)
 return out
def replay(train,test):
 history=[profile(p) for p in sorted(train.iterdir()) if p.is_dir()]
 rows=[]
 for p in sorted(test.iterdir()):
  if not p.is_dir():continue
  m,e,end=obs(p);t0=m['start_ms'];duration=(end-t0)/1000
  for split in ['same-family','cross-family']:
   h=[z for z in history if z['end_ms']<t0 and (z['family']==p.name.split('-')[0])==(split=='same-family')]
   for a in [.1,.2,.4,.6,.8]:
    stamp=t0+(end-t0)*a;s=snapshot(m,((t,f) for t,f in e if t<=stamp),stamp);q=forecast(m,s,h)
    rows.append(dict(run=p.name,split=split,workers=m['workers'],checkpoint=a)|quantify(duration*a,duration*(1-a),q))
 return history,rows
def historic(path):
 jobs=sorted(csv.DictReader(path.open(encoding='utf8'),delimiter='\t'),key=lambda x:x['started_utc']);rows=[]
 for tar in jobs:
  # Each graph replicate is a separate held-out graph. No target outcomes or counters.
  train=[x for x in jobs if x['finished_utc']<tar['started_utc'] and x['sha256']!=tar['sha256'] and all(x[k]==tar[k] for k in ['scenario','n_cells','workers_requested','package_version'])]
  for a in [.1,.2,.4,.6,.8]:
   duration=float(tar['elapsed_seconds']);t=duration*a;sims=[float(x['elapsed_seconds']) for x in train]
   pred=None
   if len(sims)>=2 and min(sims)>t:
    med=st.median(sims);pred=dict(pct=100*t/med,remaining_s=med-t,range_s=[.4*(min(sims)-t),2.5*(max(sims)-t)])
   rows.append(dict(run=tar['run_id'],workers=int(tar['workers_requested']),checkpoint=a)|quantify(t,duration-t,pred))
 return rows
if __name__=='__main__':
 train,test,nf,target=map(Path,sys.argv[1:]);target.mkdir(exist_ok=True);h,rows=replay(train,test)
 hist=historic(nf);(target/'history.json').write_text(json.dumps(h));(target/'predictions.json').write_text(json.dumps(rows+hist))
 s={k:summary([x for x in rows if x['split']==k]) for k in ['cross-family','same-family']};s['historical_nf_prior_only']=summary(hist)
 s['by_worker']={str((k,w)):summary([x for x in rows if x['split']==k and x['workers']==w])['all'] for k in ['cross-family','same-family'] for w in [1,4]}
 def stability(keys,z):
  groups={}
  for x in z:
   if x['issued']:groups.setdefault(tuple(x[k] for k in keys),[]).append(x['estimated_pct'])
  steps=[b-a for seq in groups.values() for a,b in zip(seq,seq[1:])]
  return dict(adjacent_issued_pairs=len(steps),backward_revisions=sum(i<0 for i in steps),largest_drop_pp=max([0]+[-i for i in steps]))
 s['stability']={k:stability(['run'],[x for x in rows if x['split']==k]) for k in ['cross-family','same-family']}
 (target/'report.json').write_text(json.dumps(s,indent=2))
