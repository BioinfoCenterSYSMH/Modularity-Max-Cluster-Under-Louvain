from pathlib import Path
import subprocess as sp,time,hashlib,os,json
d=Path(__file__).resolve().parent;t=d/'test';t.mkdir(exist_ok=True);R='C:/Program Files/R/R-4.6.0/bin/x64/Rterm.exe'
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',LC_ALL='C',LANG='C')
def go(mode,name):
 f=(t/(name+'-'+mode+'.log')).open('w');p=sp.Popen([R,'--vanilla','--slave','-f',str(d/'test.R'),'--args',mode,name],stdout=f,stderr=sp.STDOUT,env=env);f.close();return p
def wait(p,cond):
 st=time.time()
 while not cond():
  if p.poll()!=None or time.time()-st>300:raise RuntimeError((p.args,p.poll()))
  time.sleep(.02)
def sig(z):
 return {p.name:[hashlib.sha256((p/'data.rds').read_bytes()).hexdigest(),(p/'data.rds').stat().st_mtime_ns] for p in z.glob('tile-*') if p.is_dir()}
for mode in ('kill','graceful'):
 name=mode+'-'+str(time.time_ns());z=t/name;p=go('start',name)
 wait(p,lambda:(z/'tile-000001/data.rds').exists() and list(z.glob('attempt-*/working-*')))
 old=sig(z)
 if mode=='kill':p.kill();p.wait();assert p.returncode!=0
 else:
  # Directly use public pause in a second R session; one large later tile also exercises the writer lock.
  q=go('lock',name);s=go('pause',name);assert q.wait()==0 and s.wait()==0 and p.wait()==0
 assert 0<len(sig(z))<10
 kept=sig(z);q=go('resume',name);assert q.wait()==0, (t/(name+'-resume.log')).read_text(errors='replace')
 assert all(sig(z)[k]==v for k,v in kept.items())
 j=json.loads((t/(name+'-verified.json')).read_bytes());print(mode,len(kept),j,flush=True)
 (t/(mode+'.json')).write_text(json.dumps(dict(run=name,committed_before_restart=len(kept),old_receipts_unchanged=True,**j),indent=2))

