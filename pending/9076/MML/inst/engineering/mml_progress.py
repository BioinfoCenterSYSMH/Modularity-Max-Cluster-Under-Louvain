"""Read-only exact coverage and optional empirical wall-time forecast, Python 3.9+."""
import argparse,json,time,math,statistics,itertools,html,bisect
from collections import defaultdict,deque
from fractions import Fraction as F
from pathlib import Path

# Coordinates (x,0),(x,1) bracket the point x. Every interval is half-open
# in this lifted order. This preserves a missing point between two open ends.
def join(xs):
 out=[]
 for a,b in sorted(xs):
  if a>=b:continue
  if out and a<=out[-1][1]:out[-1]=(out[-1][0],max(b,out[-1][1]))
  else:out.append((a,b))
 return out
def intersect(x,y):
 i=j=0;out=[]
 while i<len(x) and j<len(y):
  a,b=x[i];c,d=y[j]
  if max(a,c)<min(b,d):out.append((max(a,c),min(b,d)))
  if b<=d:i+=1
  if d<=b:j+=1
 return out
def diff(x,y):
 out=[];j=0
 for a,b in x:
  while j<len(y) and y[j][1]<=a:j+=1
  k=j
  while k<len(y) and y[k][0]<b:
   c,d=y[k]
   if a<c:out.append((a,min(b,c)))
   a=max(a,d)
   if a>=b:break
   k+=1
  if a<b:out.append((a,b))
 return out
def length(x):return sum((b[0]-a[0] for a,b in x),F(0))
def strings(x):return [[str(a[0]),str(b[0]),a[1]==0,b[1]==1] for a,b in x]
def decode(lines):
 t=None
 for line in lines:
  if not line.endswith('\n'):break
  f=line.rstrip('\r\n').split('\t')
  if f[0]=='@':t=int(f[1]);continue
  if t is None or len(f)!=9:raise ValueError('Invalid journal')
  yield t,f
def records(d):
 p=d/'coverage.tsv'
 if not p.exists():return []
 with p.open(encoding='utf8') as h:return list(decode(h))
class Tail:
 """Only consume complete appended records. A partially written line is retried."""
 def __init__(self,path):self.path=path;self.off=0;self.stamp=None
 def new(self):
  if not self.path.exists():return
  with self.path.open('rb') as f:
   f.seek(self.off)
   for raw in f:
    if not raw.endswith(b'\n'):return
    self.off+=len(raw);a=raw.decode('ascii').rstrip('\r\n').split('\t')
    if a[0]=='@':self.stamp=int(a[1]);continue
    if len(a)!=9 or self.stamp is None:raise ValueError('Incomplete journal structure')
    yield self.stamp,a
def snapshot(meta,events,now,end=None,carry=None):
 if end is not None:now=min(now,end)
 units=None;U=None;tail=None;has_tail=False;roots={};root_domains={};closed=set();started=set();done=defaultdict(list);direct=defaultdict(list)
 known=[];work={};isol=set();cert=[];leaves=recent=0;unique=None;phase='preparation';roots_cpu=defaultdict(float);parked={};claimed=set()
 rate=deque()
 if carry and 'v' in carry:
  units,U,tail,has_tail,roots,root_domains,closed,started,done,direct,known,work,isol,cert,leaves,unique,phase,roots_cpu,parked,claimed,rate=carry['v']
 def span(lo,hi,lc,rc):
  a=(F(lo),int(lc=='0'));b=(U,1) if hi=='Inf' else (F(hi),int(rc=='1'))
  return (max((F(0),0),a),min((U,1),b))
 for stamp,f in events:
  if stamp>now:continue
  e,rt,un,l,h,lc,rc,extra,worker=f;r=int(rt);u=int(un)
  if e=='plan':
   units=int(extra);tail=F(h);has_tail=(l=='Inf' or F(l)>=tail);U=tail if l=='Inf' else min(F(l),tail);phase='enumeration'
   if has_tail:cert.append(((tail,0),(tail,1)))
   continue
  if e=='merge':phase='merge';continue
  if e=='tables':phase='scoring / building output';unique=int(extra);continue
  if e=='rootcpu':roots_cpu[r]+=int(extra)/1e9;continue
  if e=='claim':claimed.add(extra);continue
  if e=='work_end':work.pop(worker,None);continue
  if l=='-' or U is None:continue
  s=span(l,h,lc,rc)
  if e=='root':roots[r]=s;root_domains[r]=[l,h,lc=='1',rc=='1']
  elif e=='running':started.add(r)
  elif e=='closed':closed.add(r)
  elif e=='certified':cert.append(s)
  elif e=='direct':direct[u].append(s)
  elif e=='known':known.append(s)
  elif e=='park':parked[extra]=(r,s)
  elif e=='working':work[worker]=(r,u,s)
  elif e=='leaf':
   leaves+=1
   if stamp>now-60000:
    if rate and rate[-1][0]==stamp:rate[-1][1]+=1
    else:rate.append([stamp,1])
   done[u].append(s)
   if l==h and lc==rc=='1':isol.add(F(l))
 while rate and rate[0][0]<=now-60000:rate.popleft()
 recent=sum(k for _,k in rate)
 if carry is not None:
  known=join(known);cert=join(cert)
  for key in claimed.intersection(parked):del parked[key];claimed.remove(key)
  carry['v']=(units,U,tail,has_tail,roots,root_domains,closed,started,done,direct,known,work,isol,cert,leaves,unique,phase,roots_cpu,parked,claimed,rate)
 complete=end is not None and end<=now
 elapsed=max(0,(min(end,now) if complete else now)-meta['start_ms'])/1000
 ans=dict(elapsed_s=round(elapsed,3),phase='complete' if complete else phase,job_complete=complete,
  leaves=leaves,recent_leaves_per_min=round(recent*60/min(60,max(elapsed,.001)),2),
  globally_deduplicated_partitions=unique,roots_done=len(closed) if U is not None else None,
  roots_total=len(roots) if U is not None else None,progress_estimate=None)
 if U is None:return ans
 ax=[((F(0),0),(U,1))];common=ax;analytic=ax
 for u in range(1,units+1):
  direct[u]=join(direct[u]);done[u]=join(done[u]+direct[u]);common=intersect(common,done[u]);analytic=intersect(analytic,direct[u])
 if not units:common=[];analytic=[]
 exact=join(common+cert+[roots[r] for r in closed]);analytic=join(analytic+cert)
 missing=diff(ax,exact);active=join(s for r,u,s in work.values() if r not in closed)
 active=intersect(active,missing);queued=join(list(roots[r] for r in roots if r not in started)+known)
 queued=diff(intersect(queued,missing),active);unknown=diff(diff(missing,active),queued)
 frac=length(exact)/U if U else (F(0) if missing else F(1))
 beginnings=[a for a,b in exact];pts=[]
 for x in sorted(isol):
  j=bisect.bisect_right(beginnings,(x,0))-1
  if j>=0 and (x,1)<=exact[j][1]:pts.append(x)
 waiting={i:(r,s) for i,(r,s) in parked.items() if i not in claimed and r not in closed}
 ans.update(axis_max=str(U),singleton_tail_start=str(tail),singleton_tail_within_requested_domain=has_tail,coverage_fraction=str(frac),coverage_pct=float(frac*100),
   missing_points=[str(a[0]) for a,b in missing if a[0]==b[0]],
   observed_singleton_coordinates=len(isol),global_certified_singleton_coordinates=len(pts),point_coordinates=[str(x) for x in pts],
   enumeration_cpu_s=sum(roots_cpu.values()) if roots_cpu else None,
   all_points_solved=not missing,closed= strings(exact),direct=strings(analytic),
   active_domains=strings(active),known_domains=strings(queued),unlocated=strings(unknown),
   parked_domains=strings(join(s for r,s in waiting.values())),worker_bounds={k:dict(root=r,unit=u,domain_on_axis=strings(join([a]))) for k,(r,u,a) in work.items() if r not in closed},
   roots={r:dict(state='closed' if r in closed else 'running' if r in started else 'queued',
       domain=root_domains[r],domain_on_axis=strings(join([s])),covered=strings(intersect([s],exact)),remaining_domains=strings(diff(join([s]),exact)),
       cpu_s=roots_cpu.get(r),parked_children=0 if r in closed else sum(i not in claimed and rr==r for i,(rr,_) in parked.items())) for r,s in roots.items()})
 return ans
def forecast(meta,s,history):
 # Each reference is an independent completed run with a frozen profile.
 # Compare elapsed time to reach the same leaf count *per cell*, and model
 # the remaining WALL, which includes output and the last worker's tail.
 candidates=[];cpu=[];n=meta['cells'];t=s['elapsed_s'];x=s['leaves']/n
 if s['job_complete']:return dict(pct=100,remaining_s=0,range_s=[0,0],grade='finished')
 for h in history:
  if (str(meta['workers']),meta['cap'],meta['domain'],meta['version'])!=(str(h['workers']),h['cap'],h['domain'],h['version']):continue
  if not .4<=h['cells']/n<=2.5:continue
  prior=h['seconds']*(n/h['cells'])**1.5
  curve=h['curve'];hit=next((pt for pt in curve if pt[0]>=x),None) if x>0 else None
  if x and hit and hit[1]>0:
   factor=min(4,max(.25,t/hit[1]));rem=max(0,h['seconds']-hit[1])*factor
   pred=.75*rem+.25*max(0,prior-t)
   if len(hit)>2 and hit[2] and h.get('enum_cpu') and s.get('enumeration_cpu_s'):
    cpu.append(max(0,h['enum_cpu']-hit[2])*s['enumeration_cpu_s']/hit[2])
  else:pred=prior-t
  candidates.append(pred)
 if len(candidates)<2 or min(candidates)<=0:return None
 lo,hi=min(candidates)*.4,max(candidates)*2.5
 if hi/lo>30:return None
 m=statistics.median(candidates)
 estcpu=statistics.median(cpu) if len(cpu)>=2 else None
 return dict(pct=min(99.9,round(100*t/(t+m),1)),remaining_s=round(m,3),range_s=[round(lo,3),round(hi,3)],
  remaining_enumeration_cpu_s=estcpu,enum_work_pct=(round(100*s['enumeration_cpu_s']/(s['enumeration_cpu_s']+estcpu),1) if estcpu is not None else None),
  pct_range=[round(100*t/(t+hi),1),round(100*t/(t+lo),1)],grade='exploratory empirical range',references=len(candidates))
def readrun(d,at=None):
 m=json.loads((d/'run.json').read_text());ev=records(d)
 try:end=float((d/'complete').read_text())
 except (FileNotFoundError,ValueError):end=None
 now=time.time()*1000 if at is None else at
 return m,ev,now,end
def save_profile(run,m,end,group,out):
 if end is None or not group:raise ValueError('A completed run and a comparable workload/hardware family are required.')
 leaves=0;cpu=0;curve=[]
 for stamp,rows in itertools.groupby(records(run),key=lambda x:x[0]):
  for _,f in rows:
   if f[0]=='leaf':leaves+=1
   if f[0]=='rootcpu':cpu+=int(f[7])/1e9
  if not curve or leaves/m['cells']>curve[-1][0]:curve.append([leaves/m['cells'],max(.001,(stamp-m['start_ms'])/1000),cpu])
 h={k:m[k] for k in ('cells','workers','version','cap','domain')}
 h.update(seconds=(end-m['start_ms'])/1000,curve=curve,enum_cpu=cpu,family=group,end_ms=end)
 with out.open('x',encoding='utf8') as f:json.dump([h],f)
def allowed_history(m,hs,family):
 return [h for h in hs if family and h.get('family')==family and h.get('end_ms',float('inf'))<m['start_ms']]
def render(s):
 U=F(s.get('axis_max','0'));palette={'closed':'#16714f','direct':'#7352a3','active_domains':'#ea9c32','known_domains':'#7caed2','unlocated':'#d8dcdf'}
 out=['<!doctype html><meta charset="utf-8"><title>MML search coverage</title><h1>MML resolution coverage</h1>',
      '<p>Green completed · Purple mathematically solved · Orange active bounds · Blue discovered / queued bounds · Gray unlocated. Vertical lines mark point domains. Area measures resolution, not time.</p>']
 for log in [False,True]:
  scale=(lambda x:math.log1p(float(x))) if log else float
  out+=['<h3>'+('log(1+r)' if log else 'Linear r')+'</h3><svg viewBox="0 0 1000 34" width="100%" height="34">']
  for k in ('unlocated','known_domains','active_domains','closed','direct'):
   for a,b,lc,rc in s.get(k,[]):
    x,y=[997*scale(F(t))/scale(U) if U else 0 for t in (a,b)]
    out+=[f'<rect x="{x:.3f}" y="2" width="{max(1 if a==b else .05,y-x):.3f}" height="27" fill="{palette[k]}"><title>{k} {"[" if lc else "("}{a}, {b}{"]" if rc else ")"}</title></rect>']
  for i in s.get('point_coordinates',[]):
   x=997*scale(F(i))/scale(U) if U else 0;out+=[f'<path d="M{x:.3f} 27v5" stroke="#143b30"><title>Certified point {i}</title></path>']
  out+=['</svg>']
 out+=['<pre>'+html.escape(json.dumps({k:v for k,v in s.items() if k not in (*palette,'roots','point_coordinates')},indent=2))+'</pre>']
 out+=['<details><summary>Initial tasks and their remaining ranges</summary><pre>'+html.escape(json.dumps(s.get('roots',{}),indent=2))+'</pre></details>']
 return '\n'.join(out)
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('run',type=Path);p.add_argument('--html',type=Path);p.add_argument('--json',type=Path);p.add_argument('--history',type=Path);p.add_argument('--status',type=Path,help='status.json produced by the existing Linux mml_watch.py');p.add_argument('--every',type=float,default=0)
 p.add_argument('--family',help='Same graph preparation, workload and hardware class as the supplied historical runs.')
 p.add_argument('--save-profile',type=Path,help='Write a completed, labeled reference profile to a new JSON file.')
 a=p.parse_args()
 old_busy=None;cursor=Tail(a.run/'coverage.tsv');carry={}
 while True:
  manifest=json.loads((a.run/'run.json').read_text()) if (a.run/'run.json').is_file() else {}
  if manifest.get('format')!='mml-progress-1':
   path=a.status or a.run/'status.json';t=json.loads(path.read_text());sa=t.get('sample') or {};rows=list(t.get('native',{}).values())
   s=dict(phase=t.get('state'),snapshot_at=sa.get('time'),elapsed_s=t.get('summary',{}).get('seconds'),busy_cores=sa.get('r_busy_cores'),memory=sa.get('memory'),coverage_fraction=None,roots_done=None,roots_total=None,progress_estimate=None,globally_deduplicated_partitions=None,leaves=sum(x.get('counts',{}).get('recorded_leaves',0) for x in rows),workers=[{k:x.get(k) for k in ('worker','component','root','phase','node','nlevel','r')} for x in rows if x.get('worker') is not None],reason='This recorder logged worker positions, without closure receipts.')
   print(json.dumps(s,ensure_ascii=False),flush=True)
   if a.json:a.json.write_text(json.dumps(s,indent=2),encoding='utf8')
   if a.html:a.html.write_text(render(s),encoding='utf8')
   if not a.every:break
   time.sleep(max(1,a.every));continue
  m=manifest
  try:end=float((a.run/'complete').read_text())
  except (FileNotFoundError,ValueError):end=None
  # Select the display timestamp after reading the batch, including records
  # published while this reader was catching up.
  batch=list(cursor.new());now=time.time()*1000
  s=snapshot(m,batch,now,end,carry)
  if (a.run/'interrupted').exists() and not s['job_complete']:s['phase']='interrupted'
  s['progress_estimate']=forecast(m,s,allowed_history(m,json.loads(a.history.read_text()) if a.history else [],a.family))
  if a.save_profile:save_profile(a.run,m,end,a.family,a.save_profile)
  if a.status:
   t=json.loads(a.status.read_text());sample=t.get('sample') or {};s['busy_cores']=sample.get('r_busy_cores');s['memory']=sample.get('memory');s['telemetry_at']=sample.get('time')
  elif not s['job_complete'] and s['phase']!='interrupted':
   try:
    import psutil
    proc=psutil.Process(m['pid']);mem=proc.memory_info()
    if proc.create_time()*1000<=m['start_ms']+1000:
     c=proc.cpu_times();tick=time.monotonic();used=c.user+c.system
     s['memory']={'scope':'process RSS bytes','current':mem.rss,'peak':getattr(mem,'peak_wset',None)}
     if old_busy:s['busy_cores']=(used-old_busy[0])/max(.001,tick-old_busy[1])
     old_busy=(used,tick)
   except (ImportError,OSError,ValueError):pass
   except Exception as ex:
    if ex.__class__.__module__.split('.')[0]!='psutil':raise
  if a.html:a.html.write_text(render(s),encoding='utf8')
  if a.json:a.json.write_text(json.dumps(s,indent=2),encoding='utf8')
  print('phase',s['phase'],'elapsed (s)',s['elapsed_s'],'resolution coverage',s.get('coverage_fraction','unknown'),'roots',s['roots_done'],'/',s['roots_total'],'local leaves',s['leaves'],'leaves/min',s['recent_leaves_per_min'],'global partitions',s['globally_deduplicated_partitions'],'forecast',s['progress_estimate'] or 'insufficient comparable history','busy cores',s.get('busy_cores'),'memory',s.get('memory'),flush=True)
  if not a.every or s['phase'] in ('complete','interrupted'):break
  time.sleep(max(1,a.every))
if __name__=='__main__':main()
